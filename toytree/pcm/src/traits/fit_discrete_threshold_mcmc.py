"""Bayesian inference of an ordered trait from Brownian or OU liabilities."""

import time
import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src.sim._utils import validate_bool, validate_finite_float
from toytree.pcm.src.traits._threshold_diagnostics import (
    chain_diagnostics,
    chain_diagnostics_batch,
    diagnostic_chunk_size,
)
from toytree.pcm.src.traits._threshold_model import (
    PRIOR_VERSION,
    ThresholdTreeModel,
    cutpoints,
    ordered_labels,
    resolve_priors,
)
from toytree.pcm.src.traits._threshold_sampler import sample_chains
from toytree.utils import ToytreeError

__all__ = [
    "PCMDiscreteThresholdMCMCFitResult",
    "fit_discrete_threshold_mcmc",
    "infer_ancestral_states_discrete_threshold",
]


def _summarize(draws, fixed, complete):
    """Summarize complete chains and distinguish fixed from unmoving quantities."""
    record = dict.fromkeys(
        (
            "mean",
            "sd",
            "median",
            "lower",
            "upper",
            "rhat",
            "ess_bulk",
            "ess_tail",
            "ess_mean",
            "mcse_mean",
        ),
        np.nan,
    )
    record["fixed"] = bool(fixed)
    if not complete:
        record["status"] = "incomplete"
        return record
    record.update(
        zip(("lower", "median", "upper"), np.quantile(draws, [0.025, 0.5, 0.975]))
    )
    scale = np.max(np.abs(draws))
    record["mean"] = float(np.mean(draws / scale) * scale) if scale else 0.0
    record["sd"] = float(np.std(draws / scale, ddof=1) * scale) if scale else 0.0
    if fixed:
        record["status"] = "fixed"
        record["mcse_mean"] = 0.0
        record["sd"] = 0.0
        return record
    record.update(chain_diagnostics(draws))
    reliable = (
        np.isfinite(record["rhat"])
        and record["rhat"] <= 1.01
        and record["ess_bulk"] >= 400
        and record["ess_tail"] >= 400
    )
    record["status"] = "passed" if reliable else "check_mixing"
    return record


def _summarize_block(draws, fixed, complete):
    """Summarize a bounded group of quantities without changing scalar conventions."""
    fixed = np.asarray(fixed, dtype=bool)
    if not complete:
        return [_summarize(None, bool(f), False) for f in fixed]
    # Bound resident mapped pages as well as the numerical work buffers.
    from toytree.pcm.src.traits._threshold_execution import read_draw_columns

    draws = read_draw_columns(draws)
    # Quantity-first contiguous buffers keep reductions equivalent to scalar calls.
    values = np.ascontiguousarray(np.moveaxis(draws, 2, 0))
    scale = np.max(np.abs(values), axis=(1, 2))
    normalized = values / np.where(scale == 0, 1, scale)[:, None, None]
    means = normalized.mean(axis=(1, 2)) * scale
    sd = normalized.std(axis=(1, 2), ddof=1) * scale
    quantiles = np.quantile(values, [0.025, 0.5, 0.975], axis=(1, 2))
    diagnostics = chain_diagnostics_batch(np.moveaxis(values[~fixed], 0, 2))
    records = []
    active = 0
    for index, is_fixed in enumerate(fixed):
        record = dict(
            mean=float(means[index]),
            sd=float(sd[index]),
            lower=float(quantiles[0, index]),
            median=float(quantiles[1, index]),
            upper=float(quantiles[2, index]),
            fixed=bool(is_fixed),
        )
        if is_fixed:
            record.update(
                rhat=np.nan,
                ess_bulk=np.nan,
                ess_tail=np.nan,
                ess_mean=np.nan,
                mcse_mean=0.0,
                sd=0.0,
                status="fixed",
            )
        else:
            record.update(
                {key: float(value[active]) for key, value in diagnostics.items()}
            )
            active += 1
            passed = (
                np.isfinite(record["rhat"])
                and record["rhat"] <= 1.01
                and record["ess_bulk"] >= 400
                and record["ess_tail"] >= 400
            )
            record["status"] = "passed" if passed else "check_mixing"
        keys = (
            "mean",
            "sd",
            "median",
            "lower",
            "upper",
            "rhat",
            "ess_bulk",
            "ess_tail",
            "ess_mean",
            "mcse_mean",
            "fixed",
            "status",
        )
        records.append({key: record[key] for key in keys})
    return records


@dataclass(repr=False)
class PCMDiscreteThresholdMCMCFitResult:
    """Posterior samples and sampling diagnostics for one ordered BM or OU trait.

    This is a posterior result, without an observed log likelihood, AIC, or
    ML standard errors. ``model`` is ``threshold-BM`` or ``threshold-OU``;
    diffusion is fixed to one squared liability unit per branch-time unit.
    ``state_labels`` gives
    category order; ``priors`` and ``prior_version`` record the exact proper
    priors. ``thresholds_input=None`` identifies estimated positive gaps for
    more than two categories. The first cut is always zero.

    ``group_liability_draws`` has shape (chains, retained draws, unique liability
    groups), contracting exactly zero-length edges. ``node_groups`` maps every
    node index to its group. ``liability_draws`` expands these to node order on
    access; ``threshold_draws`` has shape (chains, retained draws, nstates-1).
    ``storage_path`` identifies persistent storage, or None for memory results.
    Persistent arrays are read-only memory maps whose directory must remain
    available. ``execution_provenance`` records the sampler and numerical
    environment. ``get_liability_draws(nodes)`` selects integer node indices;
    unlike ``liability_draws``, it allocates only the requested nodes.
    Arrays retain chain identity and order; never concatenate chains before
    calculating sampling diagnostics. Numerical failures leave NaNs after each
    chain's last retained draw, with an error in ``chain_diagnostics``.

    ``complete`` requires every requested sweep of every chain to finish.
    ``converged`` additionally requires rank-normalized split/folded R-hat <=
    1.01 and bulk/tail ESS >= 400 for every nonfixed unique liability, cut and
    log gap. This operational check does not prove convergence or model fit.
    Fixed quantities have zero MCSE and undefined R-hat/ESS. An unmoving sampled
    quantity has undefined diagnostics and fails the check. ``summary`` reports
    mean, sample SD, median, equal-tail 95% credible interval and diagnostics;
    incomplete results deliberately have no pooled posterior summaries.
    ``parameter_summary`` selects root/cuts/log gaps and OU process parameters;
    ``liability_summary``
    expands group summaries to integer node indices. MCSE is uncertainty in
    the estimated posterior mean, distinct from the posterior SD.

    ``run_history`` records diagnostic checkpoints for optional bounded runs;
    it is empty for ordinary fixed-length calls. ``stopping_reason`` is None
    for those calls, otherwise diagnostics_passed, max_steps_reached, or
    sampling_failed. For OU, ``chain_diagnostics`` also records alpha proposal,
    acceptance, invalid-proposal and tuning-step counts, plus
    ``alpha_proposal_sd``: the final proposal SD in log-alpha coordinates.
    Counters include burnin; tuning freezes before retained sampling. A fixed
    alpha has no proposals. OU blocked runs also report optimum_joint_updates,
    root_joint_updates and shared_joint_updates (exact conditional draws), plus
    joint_roundoff_corrections (scalar inward rounding steps). Their additional
    alpha_joint_proposals, alpha_joint_accepts, alpha_joint_invalid_proposals,
    alpha_joint_support_rejections and alpha_joint_tuning_steps describe the
    innovation-coordinate alpha move; alpha_joint_proposal_sd is its final
    log-alpha proposal SD. These counts include burnin. R-hat/ESS assess the
    retained chains.

    ``probability_diagnostics`` is populated when an ancestral
    probability precision target is requested; its index is (group, state),
    with original nodes mapped through ``node_groups``. ``converged`` retains
    the coordinate-based rule above, so a bounded run can reach its budget
    with converged=True while probability checks remain unsatisfied.

    OU ``alpha_draws`` has shape (chains, draws); ``optimum_draws`` has shape
    (chains, draws, regimes), ordered by ``regime_labels``. Both are views of
    ``process_draws`` and are None for BM. Alpha is in inverse branch-time units;
    optima are in identified liability units. ``regime_codes`` gives each node's
    incoming-edge regime index (the root code specifies a tied root optimum).
    ``alpha_input`` and ``optimum_input`` record fixed values or None for estimated
    parameters. ``time_scale`` is maximum root-to-tip duration. ``identifiability``
    records a conditional mean-design check, separate from sampling convergence.
    A full-rank design does not guarantee identification from categories.

    ``root_model`` records prior, fixed or optimum conditioning. A root tied to
    an estimated optimum retains that optimum's posterior uncertainty. OU
    ``converged`` also requires alpha, log-alpha and all estimated optima to pass.
    Half-life intervals should be computed from log(2)/alpha_draws, not by
    transforming a mean alpha. Parameter draws must remain paired with liabilities
    and cuts when predicting or reconstructing.

    Sampling integrates estimated root, threshold and OU parameter uncertainty
    under the stated priors, conditional on the supplied tree, fixed diffusion,
    supplied regimes and any fixed parameter values. It does not include tree
    uncertainty, observation
    misclassification, or uncertainty in parameters fixed by the caller.
    """

    state_labels: tuple
    trait_name: str
    nobs: int
    nobserved_groups: int
    root_state: object
    thresholds_input: object
    priors: dict
    group_liability_draws: np.ndarray = field(repr=False)
    threshold_draws: np.ndarray = field(repr=False)
    node_groups: np.ndarray = field(repr=False)
    root_group: int
    sample_steps: np.ndarray
    chain_seeds: tuple
    sampler_settings: dict
    chain_diagnostics: pd.DataFrame
    summary: pd.DataFrame
    complete: bool
    converged: bool
    sampler_message: str
    data_fingerprint: str = field(repr=False)
    storage_path: str | None = None
    execution_provenance: dict = field(default_factory=dict)
    run_history: pd.DataFrame = field(default_factory=pd.DataFrame, repr=False)
    stopping_reason: str | None = None
    probability_diagnostics: pd.DataFrame | None = field(default=None, repr=False)
    process_draws: np.ndarray | None = field(default=None, repr=False)
    root_model: str | None = None
    regime_labels: tuple = ()
    regime_codes: np.ndarray | None = field(default=None, repr=False)
    regime_supplied: bool = False
    alpha_input: float | None = None
    optimum_input: tuple = ()
    time_scale: float | None = None
    identifiability: dict = field(default_factory=dict, repr=False)
    model: str = field(default="threshold-BM", init=False)
    prior_version: str = field(default=PRIOR_VERSION, init=False)

    @property
    def alpha_draws(self):
        """OU alpha samples (chain, draw), in inverse branch-time units; None for BM."""
        return None if self.process_draws is None else self.process_draws[:, :, 0]

    @property
    def optimum_draws(self):
        """OU optima (chain, draw, regime), ordered by regime_labels; None for BM."""
        return None if self.process_draws is None else self.process_draws[:, :, 1:]

    @property
    def liability_draws(self):
        """Return posterior liabilities in full node order (chains, draws, nodes)."""
        return self.group_liability_draws[:, :, self.node_groups]

    def get_liability_draws(self, nodes):
        """Return draws for a sequence of integer node indices, in supplied order.

        The returned array has shape (chains, retained draws, selected nodes).
        Selection allocates only the requested nodes and preserves duplicates.
        Indices must be nonnegative and smaller than the original node count.
        Persistent storage must remain available while reading a mapped result.
        """
        from numbers import Integral

        raw = np.asarray(nodes, dtype=object)
        if raw.ndim != 1 or any(
            isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral)
            for value in raw
        ):
            raise ToytreeError(
                "nodes must be a sequence of valid integer node indices."
            )
        indices = np.asarray(nodes)
        if (
            indices.ndim != 1
            or (indices.size and indices.dtype.kind not in "iu")
            or np.any(indices < 0)
            or np.any(indices >= len(self.node_groups))
        ):
            raise ToytreeError(
                "nodes must be a sequence of valid integer node indices."
            )
        from toytree.pcm.src.traits._threshold_execution import read_draw_columns

        return read_draw_columns(
            self.group_liability_draws, self.node_groups[indices.astype(int)]
        )

    @property
    def root_draws(self):
        """Return root liability draws, retaining chain and iteration axes."""
        return self.group_liability_draws[:, :, self.root_group]

    @property
    def diagnostics(self):
        """Return sampling checks for each unique liability, cut and log gap."""
        return self.summary.loc[
            :,
            [
                "rhat",
                "ess_bulk",
                "ess_tail",
                "ess_mean",
                "mcse_mean",
                "fixed",
                "status",
            ],
        ].copy()

    @property
    def parameter_summary(self):
        """Return root, cut and log-gap posterior summaries in their stated units."""
        return self.summary.loc[~self.summary.index.str.startswith("liability[")].copy()

    @property
    def liability_summary(self):
        """Return posterior liability summaries for all original node indices."""
        names = [
            "root_liability" if group == self.root_group else f"liability[{group}]"
            for group in self.node_groups
        ]
        result = self.summary.loc[names].copy()
        result.index = pd.RangeIndex(len(names), name="node")
        return result

    def __repr__(self):
        """Show chain completion and mixing without suggesting an ML objective."""
        return (
            f"PCMDiscreteThresholdMCMCFitResult(model={self.model!r}, "
            f"nstates={len(self.state_labels)}, "
            f"nobs={self.nobs}, complete={self.complete}, "
            f"converged={self.converged}"
            + (
                f", stopping_reason={self.stopping_reason!r}"
                if self.stopping_reason
                else ""
            )
            + ")"
        )


def _fit(model, nchains, nsteps, burnin, thin, seed, **execution):
    """Run chains and summarize all sampled coordinates and cumulative cuts."""
    sampled = sample_chains(
        model,
        nchains=nchains,
        nsteps=nsteps,
        burnin=burnin,
        thin=thin,
        seed=seed,
        **execution,
    )
    records = pd.DataFrame(sampled.pop("chain_diagnostics"))
    complete = bool(
        records["error"].isna().all() and (records["completed_sweeps"] == nsteps).all()
    )
    liabilities = sampled["group_liability_draws"]
    cuts = sampled["threshold_draws"]
    summary = {}
    chunk = diagnostic_chunk_size(*liabilities.shape[:2])
    for start in range(0, model.ngroups, chunk):
        groups = range(start, min(model.ngroups, start + chunk))
        fixed = [g == model.root and model.root_fixed is not None for g in groups]
        records_block = _summarize_block(
            liabilities[:, :, start : start + chunk], fixed, complete
        )
        for group, record in zip(groups, records_block):
            name = "root_liability" if group == model.root else f"liability[{group}]"
            summary[name] = record
        from toytree.pcm.src.traits._threshold_execution import _release_pages

        _release_pages(liabilities)
    for index in range(model.nstates - 1):
        summary[f"threshold[{index}]"] = _summarize(
            cuts[:, :, index], index == 0 or not model.free_thresholds, complete
        )
    if model.free_thresholds:
        logs = np.log(np.diff(cuts, axis=2))
        for index in range(model.nstates - 2):
            summary[f"log_gap[{index}]"] = _summarize(
                logs[:, :, index], False, complete
            )
    if getattr(model, "is_ou", False):
        process = sampled["process_draws"]
        summary["alpha"] = _summarize(
            process[:, :, 0], model.alpha_input is not None, complete
        )
        summary["log_alpha"] = _summarize(
            np.log(process[:, :, 0]), model.alpha_input is not None, complete
        )
        for index, label in enumerate(model.regime_labels):
            summary[f"optimum[{label!r}]"] = _summarize(
                process[:, :, index + 1], not model.optimum_free[index], complete
            )
    summary = pd.DataFrame.from_dict(summary, orient="index")
    summary.index.name = "quantity"
    converged = complete and bool(summary.status.isin(["fixed", "passed"]).all())
    message = (
        "All chains completed and coordinate sampling checks passed."
        if converged
        else "All chains completed; inspect R-hat and effective sample sizes."
        if complete
        else "One or more chains failed; inspect chain_diagnostics."
    )
    result = PCMDiscreteThresholdMCMCFitResult(
        state_labels=model.labels,
        trait_name=model.name,
        nobs=model.nobs,
        nobserved_groups=model.nobserved_groups,
        root_state=model.root_input
        if getattr(model, "is_ou", False)
        else model.root_fixed,
        thresholds_input=None
        if model.free_thresholds
        else tuple(model.fixed_thresholds),
        priors=model.priors.copy(),
        node_groups=model.node_groups.copy(),
        root_group=model.root,
        sampler_settings=dict(
            nchains=int(nchains),
            nsteps=int(nsteps),
            burnin=int(burnin),
            thin=int(thin),
            njobs=execution.get("njobs", 1),
            checkpoint_interval=execution.get("checkpoint_interval", 1000),
            sampler=execution.get("sampler", "gibbs"),
        ),
        chain_diagnostics=records,
        summary=summary,
        complete=complete,
        converged=converged,
        sampler_message=message,
        data_fingerprint=model.fingerprint,
        **sampled,
    )
    result.root_model = "prior" if model.root_fixed is None else "fixed"
    if getattr(model, "is_ou", False):
        result.model = "threshold-OU"
        result.prior_version = model.prior_version
        result.root_model = model.root_model
        result.regime_labels = model.regime_labels
        result.regime_codes = model.regime_codes.copy()
        result.regime_supplied = model.regime_input is not None
        result.alpha_input = model.alpha_input
        result.optimum_input = model.optimum_input
        result.time_scale = model.time_scale
        result.identifiability = model.identifiability.copy()
    return result


def _make_model(
    tree,
    data,
    nstates,
    state_labels,
    thresholds,
    root_state,
    priors,
    *,
    model="BM",
    root_model=None,
    alpha=None,
    optimum=None,
    regime=None,
):
    """Select an explicit evolution contract without inferring generating truth."""
    if not isinstance(model, str) or model.upper() not in ("BM", "OU"):
        raise ToytreeError("model must be 'BM' or 'OU'.")
    if model.upper() == "OU":
        from toytree.pcm.src.traits._threshold_ou_model import OUThresholdTreeModel

        return OUThresholdTreeModel(
            tree,
            data,
            nstates,
            state_labels,
            thresholds,
            root_state,
            priors,
            root_model=root_model,
            alpha=alpha,
            optimum=optimum,
            regime=regime,
        )
    if alpha is not None or optimum is not None or regime is not None:
        raise ToytreeError("alpha, optimum and regime require model='OU'.")
    if (
        root_model not in (None, "prior")
        or root_model is not None
        and root_state is not None
    ):
        raise ToytreeError(
            "BM root_model must be None or 'prior', without a conflicting root_state."
        )
    return ThresholdTreeModel(
        tree, data, nstates, state_labels, thresholds, root_state, priors
    )


def _fit_with_budget(
    model,
    nchains,
    nsteps,
    burnin,
    thin,
    seed,
    *,
    max_steps=None,
    extension_steps=None,
    max_probability_mcse=None,
    probability_method="conditional",
    **execution,
):
    """Extend durable chains at fixed checkpoints under an explicit sweep cap."""
    from toytree.pcm.src.sim._utils import validate_positive_int
    from toytree.pcm.src.traits._threshold_probabilities import (
        validate_probability_method,
    )
    from toytree.pcm.src.traits._threshold_sampler import sampling_controls

    validate_probability_method(probability_method)
    # Keep historical fixed-length calls and their warnings/streams unchanged.
    if max_steps is None:
        if extension_steps is not None or max_probability_mcse is not None:
            raise ToytreeError(
                "extension_steps and max_probability_mcse require max_steps."
            )
        return _fit(model, nchains, nsteps, burnin, thin, seed, **execution)
    sampling_controls(nchains, nsteps, burnin, thin)
    maximum = validate_positive_int(max_steps, "max_steps")
    if maximum < nsteps:
        raise ToytreeError("max_steps must be at least nsteps.")
    interval = validate_positive_int(
        nsteps - burnin if extension_steps is None else extension_steps,
        "extension_steps",
    )
    if execution.get("storage_path") is None:
        raise ToytreeError("max_steps requires storage_path for resumable chains.")
    if max_probability_mcse is not None:
        max_probability_mcse = validate_finite_float(
            max_probability_mcse, "max_probability_mcse"
        )
        if not 0 < max_probability_mcse < 0.5:
            raise ToytreeError("max_probability_mcse must lie between 0 and 0.5.")

    history = []
    target = int(nsteps)
    while True:
        start = time.perf_counter()
        fit = _fit(model, nchains, target, burnin, thin, seed, **execution)
        probability_passed = None
        probability_error = np.nan
        unassessed = None
        if max_probability_mcse is not None and fit.complete:
            _, _, records = _probability_summary(model, fit, probability_method)
            # Monitor ancestral groups, including the root. Shared zero-edge
            # groups are checked once; observed/fixed indicators need no sampling.
            ancestral = set(model.node_groups[model.tree.ntips :]) | {model.root}
            diagnostics = pd.DataFrame.from_dict(
                {key: row for key, row in records.items() if key[0] in ancestral},
                orient="index",
            )
            diagnostics.index = pd.MultiIndex.from_tuples(
                diagnostics.index, names=["group", "state"]
            )
            active = diagnostics.loc[~diagnostics.fixed]
            unassessed = int((~np.isfinite(active.mcse_mean)).sum())
            probability_error = active.mcse_mean.max() if len(active) else 0.0
            probability_passed = bool(
                active.status.eq("passed").all()
                and np.isfinite(active.mcse_mean).all()
                and active.mcse_mean.le(max_probability_mcse).all()
            )
            fit.probability_diagnostics = diagnostics
        passed = fit.converged and (
            max_probability_mcse is None or probability_passed is True
        )
        active_coordinates = fit.diagnostics.loc[~fit.diagnostics.fixed]
        history.append(
            dict(
                nsteps=target,
                max_rhat=active_coordinates.rhat.max(),
                min_bulk_ess=active_coordinates.ess_bulk.min(),
                min_tail_ess=active_coordinates.ess_tail.min(),
                failed_quantities=int((active_coordinates.status != "passed").sum()),
                complete=fit.complete,
                converged=fit.converged,
                probability_passed=probability_passed,
                max_probability_mcse=probability_error,
                unassessed_probabilities=unassessed,
                seconds=time.perf_counter() - start,
            )
        )
        if not fit.complete or passed or target == maximum:
            reason = (
                "sampling_failed"
                if not fit.complete
                else "diagnostics_passed"
                if passed
                else "max_steps_reached"
            )
            fit.run_history = pd.DataFrame(history)
            fit.stopping_reason = reason
            fit.sampler_message += f" Bounded run: {reason}."
            if max_probability_mcse is not None:
                probability_status = (
                    "passed"
                    if probability_passed is True
                    else "did not pass"
                    if probability_passed is False
                    else "were not assessed because sampling was incomplete"
                )
                fit.sampler_message += (
                    f" Ancestral probability checks {probability_status}."
                )
            fit.sampler_settings.update(
                max_steps=maximum,
                extension_steps=interval,
                max_probability_mcse=max_probability_mcse,
                probability_method=probability_method,
            )
            if not passed:
                warnings.warn(
                    "Threshold bounded sampling stopped: "
                    + reason
                    + "; inspect diagnostics, run_history, "
                    "and probability_diagnostics.",
                    UserWarning,
                    stacklevel=3,
                )
            return fit
        target = min(maximum, target + interval)
        # Burnin and thinning stay fixed; checkpoints restore the RNG exactly.
        # Never retry a numerical failure automatically or discard old samples.
        execution = dict(execution, resume=True)
        seed = None


@add_subpackage_method(PhyloCompAPI)
def fit_discrete_threshold_mcmc(
    tree,
    data,
    nstates,
    *,
    model="BM",
    state_labels=None,
    thresholds=None,
    root_state=None,
    root_model=None,
    alpha=None,
    optimum=None,
    regime=None,
    priors=None,
    nchains=4,
    nsteps=10000,
    burnin=2000,
    thin=1,
    seed=None,
    njobs=1,
    storage_path=None,
    checkpoint_interval=1000,
    resume=False,
    sampler="gibbs",
    max_steps=None,
    extension_steps=None,
    max_probability_mcse=None,
    probability_method="conditional",
):
    """Sample a Brownian or OU liability underlying one ordered categorical trait.

    Use this model when categories represent intervals of an unobserved
    continuous propensity, such as low/intermediate/high expression. Liability
    follows BM increments or OU attraction toward one or more supplied-regime
    optima. This differs from a CTMC:
    the observed category alone does not determine its future transition law.
    The latent distance to a cut matters, so this fit has no CTMC rate matrix.

    Parameters
    ----------
    tree : ToyTree
        Fixed topology with finite nonnegative branch durations in consistent
        time units. Exactly zero-length edges share a liability; conflicting
        category observations on such connected nodes are errors.
    data : str, pandas.Series, or one-column pandas.DataFrame
        Feature name or observations labeled by exact node idx/name. Row order
        is irrelevant; duplicate/ambiguous identities are errors. Missing tips
        or internal nodes impose no category constraint. Known internal states
        restrict liability to an interval, without treating the category code
        as a continuous measurement. Anonymous arrays are not accepted.
    nstates : int
        Number of ordered categories, at least two, including absent categories.
    model : {"BM", "OU"}, default="BM"
        Evolution of the continuous liability, case-insensitive. OU estimates
        attraction strength and optima unless fixed below. Regimes, when supplied,
        are known edge assignments; diffusion and alpha are shared across regimes.
    state_labels : sequence of int or str, optional
        Distinct labels in increasing liability order. If omitted, use feature
        metadata or an ordered pandas categorical dtype, otherwise 0..nstates-1.
        Absent categories remain declared. Explicit and carried orders must
        agree; order is never inferred alphabetically or from observed frequency.
        Simulation thresholds/root/diffusion attributes are not fixed inputs.
    thresholds : sequence of float, optional
        Fixed nstates-1 finite, strictly increasing cut points in liability
        units, with the first exactly zero. A value equal to a cut belongs to
        the higher category: intervals are [lower, upper). None fixes the binary
        cut at zero; for more categories it estimates the remaining positive
        gaps. Diffusion is fixed to one to identify scale. Convert simulation
        cuts/root/liabilities by (value-first_cut)/sqrt(sigma2) before supplying
        arbitrary simulated parameters, with sigma2 > 0.
    root_state : float, optional
        Fixed root liability, not a category label. A numeric value requires
        root_model=None. Otherwise the root convention below applies. Known root
        categories instead belong in data and restrict the root to an interval.
    root_model : {None, "prior", "optimum"}, default=None
        With no numeric root, None uses a proper Normal root prior for BM and
        ties the root to its optimum for OU. Explicit "prior" samples a separate
        root under root_mean/root_sd. Explicit "optimum" is OU-only; it conditions
        the root at the global/root-regime optimum, without stationary root
        variance. An estimated optimum still gives posterior root uncertainty.
        A separate root and optimum can be weakly identified; inspect priors.
    alpha : float or None
        OU attraction strength in inverse branch-time units. A finite positive
        value fixes it; None estimates it under the log-alpha prior. Half-life
        is log(2)/alpha. Use model="BM" for the exact alpha=0 model; an OU posterior
        on positive alpha does not estimate a probability of BM. Invalid for BM.
    optimum : float, mapping, or None
        OU preferred liability. None estimates one per regime; a scalar fixes
        all optima. A complete regime-label mapping specifies a finite fixed
        value or None for each optimum. These are liability values, not categories
        or CTMC rates. Invalid for BM. All optima share the same category cuts.
    regime : str, pandas.Series, or None
        OU incoming-edge regimes, supplied as a feature or identity-labeled
        Series. Every nonroot edge needs a label, including zero edges; a tied
        root also needs its regime label. Duplicate/ambiguous identities, missing
        labels and incomplete optimum maps are errors. Regimes are not inferred
        and cannot switch partway along an edge. None gives one global optimum.
    priors : mapping, optional
        Proper independent priors: root_mean=0, root_sd=2 for root liability,
        log_gap_mean=0, log_gap_sd=1 for each free log gap. Means are finite;
        SDs must be positive and finite. Log-gap entries are scalars or vectors
        of length nstates-2. Gaps therefore have lognormal priors. Unrecognized
        keys are errors. Values for fixed quantities are recorded but inactive.
        BM defaults are versioned as threshold-bm-v1. OU additionally accepts
        log_alpha_mean=-log(T), log_alpha_sd=1, where T is maximum root-to-tip
        duration, giving median alpha=1/T. OU optimum_mean=0 and optimum_sd=2
        specify independent Normal priors; each is a scalar or complete regime
        label map. Root priors apply only to root_model="prior". OU defaults are
        versioned as threshold-ou-v1 and all resolved values are returned.
        Priors are scientifically
        consequential, especially with rare/absent categories. If all branch
        durations are multiplied by b at fixed diffusion, multiply liabilities,
        cuts and root-prior mean/SD by sqrt(b), and add log(b)/2 to log-gap means
        to preserve the same categorical model. Also scale OU optima and their
        prior means/SDs by sqrt(b), divide alpha by b and subtract log(b) from
        log_alpha_mean. Defaults do not transform liability priors for you.
    nchains : int, default=4
        Independent chains with independent recorded seeds; at least two.
    nsteps : int, default=10000
        Total sweeps per chain, including burnin. BM updates liabilities, root/
        subtree translations and log gaps. OU updates liabilities, optima, log
        alpha and log gaps, with no post-burnin adaptation. Use njobs to run
        independent chains concurrently.
    burnin : int, default=2000
        Initial sweeps to discard. Must be nonnegative and less than nsteps.
        OU tunes its log-alpha proposal only during these sweeps, then freezes it.
    thin : int, default=1
        Save every thin-th post-burnin sweep, starting at burnin+1. At least
        twenty draws per chain must remain. This is only an input minimum;
        reliable inference generally needs far more effective samples.
        Thinning reduces storage, not computation, and is rarely necessary.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Simulation RNG contract. Integer seeds reproduce all chain streams;
        a supplied Generator advances in place. Inspect chain_seeds for replay.
        Must be None with resume=True; saved RNG states supply the streams.
    njobs : int, default=1
        Positive worker count, capped at nchains. One runs sequentially; larger
        values use independent processes. Scheduling does not change seeded
        draws in the same numerical environment. In Python scripts, call a
        parallel fit under an ``if __name__ == "__main__":`` guard.
    storage_path : str or pathlib.Path, optional
        Directory for persistent float64 draws and checkpoints. New runs require
        an empty directory. None returns ordinary in-memory arrays; parallel
        memory runs use temporary files internally. A supplied directory returns
        read-only NumPy memory maps. Keep it available while using those arrays.
        Resumption creates a new generation, preserving earlier result views;
        old generations use disk space until the directory is removed by you.
    checkpoint_interval : int, default=1000
        Positive completed sweeps between checkpoints, also saved at completion.
        Persistent checkpoints include RNG state and committed draw checksums.
        With storage_path=None this is only an internal parallel recovery control.
    resume : bool, default=False
        Continue the stored run, requiring storage_path and seed=None. Repeat
        the same tree, observations, model, nchains, burnin and thin arguments.
        nsteps is the total target including burnin and may increase, never
        decrease; njobs and checkpoint_interval may change. Resume replays any
        uncommitted tail from the last durable checkpoint. A completed target
        rebuilds summaries without further sampling. Incompatible numerical
        environments or damaged committed data raise errors. Exactly matching
        replay is supported within the recorded numerical environment.

    sampler : {"gibbs", "blocked"}, default="gibbs"
        For OU, "gibbs" is Metropolis-within-Gibbs: truncated Gaussian liability/
        optimum draws, a log-alpha Metropolis update, and conditional log gaps.
        OU returns alpha proposal/acceptance counts and the final proposal scale.
        OU "blocked" adds exact joint updates of each free optimum and affected
        liabilities, a corresponding update for a separately estimated root,
        and a shared shift when multiple mean parameters are free. These
        preserve OU branch innovations at the current alpha and condition on
        category bounds. They retain fixed parameters, thresholds and diffusion;
        these mean updates require no proposal tuning. When alpha is estimated,
        a second log-alpha Metropolis update moves liabilities while preserving
        standardized branch innovations. Its Gaussian density normalization
        cancels the transformation Jacobian; category support and the log-alpha
        prior determine acceptance. Its separate proposal SD adapts only during
        burnin. Both centered and joint alpha updates are retained. All these
        moves target the same posterior. Inspect ESS per second and ancestral
        probability diagnostics: joint updates do not guarantee adequate mixing.
        With fixed alpha, optima and root there are no extra OU moves.
        For BM, Gibbs uses local liabilities, whole-tree and subtree translations,
        and conditional log-gap updates. Blocked adds a
        Metropolis scale move of free liabilities/gaps and, for an estimated
        root and free thresholds, a joint translation of liabilities/positive
        cuts. Both target the same posterior with diffusion fixed to one.
        Blocked is opt-in; inspect ESS per second and mixing rather than assume
        it is faster. Per-chain scale/shift proposal and acceptance counts are
        returned. Neither mode adapts after warmup. Resume requires the same
        sampler; stored execution provenance records its algorithm version.

    max_steps : int, optional
        Enable bounded extensions up to this total number of sweeps per chain,
        including the original burnin. Requires storage_path and max_steps >=
        nsteps. Check diagnostics at nsteps, then at extension_steps intervals,
        stopping when coordinate checks and any requested probability checks
        pass. None retains the ordinary fixed-length behavior. This is a sweep
        budget, not a wall-clock limit or a proof of posterior convergence.
        Numerical failure stops immediately; reaching the cap without passing
        checks warns and returns the inspectable result.
    extension_steps : int, optional
        Positive additional sweeps per diagnostic checkpoint, defaulting to
        nsteps - burnin. Requires max_steps. The last extension is shortened
        to meet the cap. Burnin is discarded only once; thinning and RNG streams
        are preserved. Disk generations retain earlier result views as above.
    probability_method : {"conditional", "indicator"}, default="conditional"
        Estimator used by optional ancestral-probability monitoring. Conditional
        averages Gaussian interval probabilities given neighboring liabilities
        and the paired cuts and OU parameters; indicator counts sampled categories.
        A free optimum and its tied root are integrated jointly. A fixed root
        with estimated cuts integrates the first log gap conditional on other
        gaps and observed liabilities. R-hat, ESS and
        MCSE are computed on the selected estimator's sequence. This option
        changes no draws at a fixed sweep budget. Precision-based stopping can
        finish at a different checkpoint. Reconstruction has the same option.
    max_probability_mcse : float, optional
        With max_steps, additionally require every nonfixed ancestral category
        probability estimator (including the root) to have R-hat <= 1.01,
        bulk and mean ESS >= 400, and Monte Carlo standard error <= this value
        in probability units. Tail ESS remains reported but does not gate a
        probability mean. Binary estimator sequences additionally require at
        least 20 effective occurrences of each outcome and every chain must
        move; insufficient events retain an explicit diagnostic status. Must be
        strictly between 0 and 0.5; e.g. 0.02 requests two percentage points.
        None monitors continuous coordinates only. A numerically constant estimator has
        undefined precision unless its constancy follows analytically from the
        model. In indicator mode an unvisited category cannot pass as a zero.
        Such categories may exhaust the budget;
        inspect probability_diagnostics and prior sensitivity explicitly.

    Returns
    -------
    PCMDiscreteThresholdMCMCFitResult
        Chain-preserving liability/cut samples, complete configuration, posterior
        summaries, rank-normalized R-hat, bulk/tail ESS, mean MCSE, and per-chain
        failure/sampling records. See the result class for dimensions and the
        operational convergence rule. Numerical chain failures retain partial
        traces but have no pooled summary. A completed poorly mixed run remains
        inspectable with converged=False. No observed likelihood/AIC is claimed.

    Notes
    -----
    The model assumes one ordered character, a known tree, error-free categories,
    and BM or OU liabilities. It does not estimate diffusion jointly with cuts,
    hidden regimes, correlated characters, stationary roots or misclassification.
    Check traces, ESS, prior sensitivity and predictive behavior before using
    ancestral probabilities. Longer chains cannot resolve weak identification.
    The threshold interpretation follows Revell (2014), doi:10.1111/evo.12300;
    rank-normalized diagnostics follow Vehtari et al. (2021),
    doi:10.1214/20-BA1221. Prior/root conventions need matching before comparison
    with another implementation.
    """
    model = _make_model(
        tree,
        data,
        nstates,
        state_labels,
        thresholds,
        root_state,
        priors,
        model=model,
        root_model=root_model,
        alpha=alpha,
        optimum=optimum,
        regime=regime,
    )
    return _fit_with_budget(
        model,
        nchains,
        nsteps,
        burnin,
        thin,
        seed,
        njobs=njobs,
        storage_path=storage_path,
        checkpoint_interval=checkpoint_interval,
        resume=resume,
        sampler=sampler,
        max_steps=max_steps,
        extension_steps=extension_steps,
        max_probability_mcse=max_probability_mcse,
        probability_method=probability_method,
    )


def _reuse_model(
    tree,
    data,
    nstates,
    state_labels,
    thresholds,
    root_state,
    priors,
    fit,
    *,
    model="BM",
    root_model=None,
    alpha=None,
    optimum=None,
    regime=None,
):
    """Resolve fit configuration while rejecting explicit incompatible settings."""
    if not isinstance(fit, PCMDiscreteThresholdMCMCFitResult):
        raise ToytreeError("model_fit must be a PCMDiscreteThresholdMCMCFitResult.")
    if not isinstance(model, str) or model.upper() not in ("BM", "OU"):
        raise ToytreeError("model must be 'BM' or 'OU'.")
    if fit.model == "threshold-OU":
        from toytree.pcm.src.traits._threshold_ou_reuse import reuse_ou_model

        return reuse_ou_model(
            tree,
            data,
            nstates,
            state_labels,
            thresholds,
            root_state,
            priors,
            fit,
            root_model=root_model,
            alpha=alpha,
            optimum=optimum,
            regime=regime,
        )
    if model.upper() != "BM" or any(x is not None for x in (alpha, optimum, regime)):
        raise ToytreeError("model_fit conflicts with the requested evolution model.")
    if root_model is not None and root_model != fit.root_model:
        raise ToytreeError("model_fit conflicts with root_model.")
    if len(ordered_labels(nstates, state_labels)) != len(fit.state_labels):
        raise ToytreeError("model_fit conflicts with nstates.")
    if (
        state_labels is not None
        and ordered_labels(nstates, state_labels) != fit.state_labels
    ):
        raise ToytreeError("model_fit conflicts with state_labels order.")
    if thresholds is not None:
        entered = cutpoints(thresholds, nstates=nstates, standardized=True)
        if fit.thresholds_input is None or not np.array_equal(
            entered, fit.thresholds_input
        ):
            raise ToytreeError("model_fit conflicts with fixed thresholds.")
    if root_state is not None:
        entered = validate_finite_float(root_state, "root_state")
        if entered != fit.root_state:
            raise ToytreeError("model_fit conflicts with root_state.")
    if priors is not None and resolve_priors(priors, nstates) != fit.priors:
        raise ToytreeError("model_fit conflicts with priors.")
    if fit.prior_version != PRIOR_VERSION:
        raise ToytreeError(
            "model_fit prior version does not match this implementation."
        )
    model = ThresholdTreeModel(
        tree,
        data,
        nstates,
        fit.state_labels,
        fit.thresholds_input,
        fit.root_state,
        fit.priors,
    )
    if model.fingerprint != fit.data_fingerprint:
        raise ToytreeError(
            "model_fit tree, aligned observations or configuration differ."
        )
    return model


def _summarize_probability_block(values, fixed):
    """Retain estimator diagnostics but assess the posterior probability mean."""
    from toytree.pcm.src.traits._threshold_probability_diagnostics import (
        probability_status,
    )

    summaries = _summarize_block(values, fixed, True)
    for index, row in enumerate(summaries):
        if not fixed[index]:
            row["status"] = probability_status(row, values[..., index])
    return summaries


def _indicator_probability_summary(model, model_fit):
    """Summarize paired category indicators, distinguishing fixed from unvisited.

    Return group-order probabilities, Monte Carlo errors, and scalar diagnostic
    records. Reuse this calculation for reconstruction and bounded monitoring so
    both apply the same rule to categories that never appear in a finite chain.
    """
    draws = model_fit.group_liability_draws
    cuts = model_fit.threshold_draws
    groups = model.ngroups
    probabilities = np.empty((groups, model.nstates))
    errors = np.empty_like(probabilities)
    records = {}
    chunk = diagnostic_chunk_size(*draws.shape[:2])
    # Each block spans nodes for one category, retaining paired cut/liability draws.
    for start in range(0, groups, chunk):
        stop = min(groups, start + chunk)
        from toytree.pcm.src.traits._threshold_execution import read_draw_columns

        liability_block = read_draw_columns(draws[:, :, start:stop])
        states = np.zeros(liability_block.shape, dtype=int)
        for cut in range(model.nstates - 1):
            states += liability_block >= cuts[:, :, cut, None]
        fixed = np.array(
            [
                model.observed[g] >= 0
                or (
                    g == model.root
                    and model.root_fixed is not None
                    and (not model.free_thresholds or model.root_fixed <= 0)
                )
                for g in range(start, stop)
            ]
        )
        for index, label in enumerate(model.labels):
            indicators = (states == index).astype(float)
            indicator_fixed = fixed.copy()
            if (
                start <= model.root < stop
                and model.root_fixed is not None
                and index == 0
            ):
                indicator_fixed[model.root - start] = True
            summaries = _summarize_probability_block(indicators, indicator_fixed)
            for offset, summary in enumerate(summaries):
                group = start + offset
                probabilities[group, index] = summary["mean"]
                errors[group, index] = summary["mcse_mean"]
                records[(group, label)] = summary
        from toytree.pcm.src.traits._threshold_execution import _release_pages

        _release_pages(draws)
    return probabilities, errors, records


def _probability_summary(model, model_fit, probability_method="conditional"):
    """Estimate categories with diagnostics for the actual estimator sequence."""
    from toytree.pcm.src.traits._threshold_execution import _release_pages
    from toytree.pcm.src.traits._threshold_probabilities import (
        conditional_category_draws,
        validate_probability_method,
    )

    validate_probability_method(probability_method)
    if probability_method == "indicator":
        result = _indicator_probability_summary(model, model_fit)
        for row in result[2].values():
            row["estimator"] = "indicator"
        return result
    probabilities = np.empty((model.ngroups, model.nstates))
    errors = np.empty_like(probabilities)
    records = {}
    for group in range(model.ngroups):
        values, fixed = conditional_category_draws(model, model_fit, group)
        summaries = _summarize_probability_block(values, fixed)
        for index, label in enumerate(model.labels):
            row = summaries[index]
            row["estimator"] = "conditional"
            probabilities[group, index] = row["mean"]
            errors[group, index] = row["mcse_mean"]
            records[(group, label)] = row
        _release_pages(model_fit.group_liability_draws)
        _release_pages(model_fit.threshold_draws)
    return probabilities, errors, records


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_discrete_threshold(
    tree,
    data,
    nstates,
    *,
    model="BM",
    state_labels=None,
    thresholds=None,
    root_state=None,
    root_model=None,
    alpha=None,
    optimum=None,
    regime=None,
    priors=None,
    nchains=4,
    nsteps=10000,
    burnin=2000,
    thin=1,
    seed=None,
    njobs=1,
    storage_path=None,
    checkpoint_interval=1000,
    resume=False,
    sampler="gibbs",
    max_steps=None,
    extension_steps=None,
    max_probability_mcse=None,
    probability_method="conditional",
    model_fit=None,
    inplace=False,
):
    """Average ancestral categories and liabilities over threshold posterior draws.

    Parameters
    ----------
    tree, data, nstates :
        Fixed tree, labeled observations and total ordered category count, as
        in fit_discrete_threshold_mcmc. Missing entries are unconstrained;
        known internal categories restrict intervals. Zero edges share exactly
        one liability. No anonymous positional arrays or ambiguous identities.
    model, state_labels, thresholds, root_state, root_model, alpha, optimum,
    regime, priors : optional
        Evolution model, ordered labels, cut/root assumptions, OU attraction and
        optima, supplied edge regimes, and proper priors. Defaults use BM with a
        Normal root prior; OU defaults tie the root to its estimated optimum.
        See the fitter for parameter units, identification and prior defaults.
    nchains, nsteps, burnin, thin, seed, sampler : optional
        MCMC controls as in the fitter; ignored when model_fit is supplied.
    njobs, storage_path, checkpoint_interval, resume : optional
        Execution controls as in fit_discrete_threshold_mcmc: independent process
        workers, optional persistent draw directory, checkpoint spacing in sweeps,
        and continuation from stored RNG states. Defaults are 1, None, 1000 and
        False. Ignored when model_fit is supplied, since no chains are run.
    max_steps, extension_steps, max_probability_mcse : optional
        Bounded sampling and ancestral probability precision controls as in
        fit_discrete_threshold_mcmc. Defaults are None. A sweep cap requires
        persistent storage, and incomplete probability diagnostics never count
        as passing. Ignored when model_fit is supplied.
    probability_method : {"conditional", "indicator"}, default="conditional"
        Estimate category probabilities by averaging conditional Normal interval
        probabilities (Rao–Blackwellization), or by counting sampled categories.
        Both pair liabilities, cuts and OU parameters from the same draw. A free
        optimum and its tied root are integrated jointly. For fixed roots with
        estimated cuts, conditional averages integrate the first log gap given
        other gaps and observed liabilities. Conditional
        estimates can reduce sampling noise but do not repair poor mixing.
        Applies also when model_fit is supplied; changes no posterior draws.
    model_fit : PCMDiscreteThresholdMCMCFitResult, optional
        Reuse posterior samples without running chains. Default-valued optional
        configuration defers to this result; explicit conflicting values raise.
        A supplied priors mapping must resolve to the same full prior settings.
        Topology, lengths, identities, aligned observations and configuration
        must match the stored fingerprint. For OU, regime=None reuses the saved
        edge map; supplying a changed map raises. Incomplete results are rejected.
        Complete results that fail mixing checks warn and retain diagnostics.
    inplace : bool, default=False
        Also add output columns as node features on the supplied tree. Category
        and posterior features carry state_labels in increasing liability order,
        with value_kind="categorical" and "probabilities", respectively. MCSE
        tuples carry descriptive component_labels; liabilities stay continuous.
        The returned DataFrame carries the same per-feature metadata.

    Returns
    -------
    dict
        model_fit and node-indexed data with {trait}_anc (most probable category;
        ties select the first in declared order), {trait}_anc_posterior (tuple
        of category probabilities in state_labels order), {trait}_anc_mcse
        (tuple of probability MCSEs using autocorrelation of the chosen estimator),
        and {trait}_liability_mean, _liability_lower, _liability_upper (equal-tail
        95% credible interval in identified liability units). Extra
        probability_diagnostics is indexed by (node, state) with estimator,
        R-hat/ESS/MCSE and an explicit status. A numerically constant estimator
        has undefined MCSE unless its constancy follows analytically from the
        model. Observed categories and analytically constant conditional
        probabilities have zero MCSE (fixed=True in these diagnostics). This
        need not imply that the ancestral category itself is certain. SD and
        quantiles in probability_diagnostics describe the estimator sequence,
        not a credible interval for a category probability. Its status assesses
        the mean using R-hat <= 1.01, bulk and mean ESS >= 400, finite MCSE,
        and movement in every chain. Tail ESS is reported without gating the
        mean: ties can make quantile ESS undefined. For balanced binary draws
        whose folded sequence is constant, R-hat uses the informative rank
        statistic alone. Binary sequences need at least 20 effective occurrences
        of each outcome; otherwise status is insufficient_events. This guard
        does not treat a smooth small conditional expectation as an event count.
        These checks cannot prove that unvisited posterior regions are absent.

        Liabilities and cuts from the same draw determine its category. These
        probabilities integrate estimated root/cut and OU process uncertainty
        under the chosen priors; thresholding posterior mean liability is not
        equivalent. OU conditionals use each draw's own alpha and optima; an
        estimated optimum tied to the root is integrated using every affected
        edge, including edges away from the root.
        Results condition on the fixed tree and diffusion and any fixed inputs.
        Known categories can have uncertain within-interval liabilities. This
        method does not reconstruct branch histories or CTMC transition rates.
    """
    from toytree.pcm.src.traits._threshold_probabilities import (
        validate_probability_method,
    )

    validate_probability_method(probability_method)
    inplace = validate_bool(inplace, "inplace")
    if model_fit is None:
        model = _make_model(
            tree,
            data,
            nstates,
            state_labels,
            thresholds,
            root_state,
            priors,
            model=model,
            root_model=root_model,
            alpha=alpha,
            optimum=optimum,
            regime=regime,
        )
        model_fit = _fit_with_budget(
            model,
            nchains,
            nsteps,
            burnin,
            thin,
            seed,
            njobs=njobs,
            storage_path=storage_path,
            checkpoint_interval=checkpoint_interval,
            resume=resume,
            sampler=sampler,
            max_steps=max_steps,
            extension_steps=extension_steps,
            max_probability_mcse=max_probability_mcse,
            probability_method=probability_method,
        )
    else:
        model = _reuse_model(
            tree,
            data,
            nstates,
            state_labels,
            thresholds,
            root_state,
            priors,
            model_fit,
            model=model,
            root_model=root_model,
            alpha=alpha,
            optimum=optimum,
            regime=regime,
        )
    if not model_fit.complete:
        raise ToytreeError(
            "Cannot reconstruct from incomplete chains; inspect chain_diagnostics."
        )
    if not model_fit.converged:
        warnings.warn(
            "Threshold chains need further mixing checks; "
            "inspect model_fit.diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    probabilities, errors, records = _probability_summary(
        model, model_fit, probability_method
    )
    selected = probabilities.argmax(axis=1)
    liabilities = model_fit.liability_summary
    name = model.name
    frame = pd.DataFrame(
        {
            f"{name}_anc": [model.labels[selected[g]] for g in model.node_groups],
            f"{name}_anc_posterior": [
                tuple(probabilities[g]) for g in model.node_groups
            ],
            f"{name}_anc_mcse": [tuple(errors[g]) for g in model.node_groups],
            f"{name}_liability_mean": liabilities["mean"].to_numpy(),
            f"{name}_liability_lower": liabilities["lower"].to_numpy(),
            f"{name}_liability_upper": liabilities["upper"].to_numpy(),
        },
        index=pd.RangeIndex(tree.nnodes, name="node"),
    )
    diagnostics = pd.DataFrame.from_dict(
        {
            (node, label): records[(group, label)]
            for node, group in enumerate(model.node_groups)
            for label in model.labels
        },
        orient="index",
    )
    diagnostics.index = pd.MultiIndex.from_tuples(
        diagnostics.index, names=["node", "state"]
    )
    # Only posterior probabilities have probability-vector semantics. MCSE
    # tuples share the order but do not sum to one, so use a descriptive key.
    frame.attrs["feature_metadata"] = {column: {} for column in frame}
    frame.attrs["feature_metadata"].update(
        {
            f"{name}_anc": {"state_labels": model.labels, "value_kind": "categorical"},
            f"{name}_anc_posterior": {
                "state_labels": model.labels,
                "value_kind": "probabilities",
            },
            f"{name}_anc_mcse": {"component_labels": model.labels},
        }
    )
    if inplace:
        for column in frame:
            tree.set_node_data(column, frame[column], inplace=True)
    return dict(model_fit=model_fit, data=frame, probability_diagnostics=diagnostics)
