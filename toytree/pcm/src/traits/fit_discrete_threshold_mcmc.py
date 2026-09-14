"""Bayesian inference of an ordered trait from Brownian latent liabilities."""

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src.sim._utils import validate_bool, validate_finite_float
from toytree.pcm.src.traits._threshold_diagnostics import chain_diagnostics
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


@dataclass(repr=False)
class PCMDiscreteThresholdMCMCFitResult:
    """Posterior samples and sampling diagnostics for one ordered BM trait.

    This is a posterior result, without an observed log likelihood, AIC, or
    ML standard errors. ``model`` is ``threshold-BM`` and diffusion is fixed
    to one squared liability unit per branch-time unit. ``state_names`` gives
    category order; ``priors`` and ``prior_version`` record the exact proper
    priors. ``thresholds_input=None`` identifies estimated positive gaps for
    more than two categories. The first cut is always zero.

    ``group_liability_draws`` has shape (chains, retained draws, unique liability
    groups), contracting exactly zero-length edges. ``node_groups`` maps every
    node index to its group. ``liability_draws`` expands these to node order on
    access; ``threshold_draws`` has shape (chains, retained draws, nstates-1).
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
    ``parameter_summary`` selects root/cuts/log gaps; ``liability_summary``
    expands group summaries to integer node indices. MCSE is uncertainty in
    the estimated posterior mean, distinct from the posterior SD.

    Sampling integrates estimated root and threshold uncertainty under the
    stated priors, conditional on the supplied tree, fixed diffusion and any
    fixed cut/root values. It does not include tree uncertainty, observation
    misclassification, or uncertainty in parameters fixed by the caller.
    """

    state_names: tuple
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
    model: str = field(default="threshold-BM", init=False)
    prior_version: str = field(default=PRIOR_VERSION, init=False)

    @property
    def liability_draws(self):
        """Return posterior liabilities in full node order (chains, draws, nodes)."""
        return self.group_liability_draws[:, :, self.node_groups]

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
            f"PCMDiscreteThresholdMCMCFitResult(nstates={len(self.state_names)}, "
            f"nobs={self.nobs}, complete={self.complete}, "
            f"converged={self.converged})"
        )


def _fit(model, nchains, nsteps, burnin, thin, seed):
    """Run chains and summarize all sampled coordinates and cumulative cuts."""
    sampled = sample_chains(
        model, nchains=nchains, nsteps=nsteps, burnin=burnin, thin=thin, seed=seed
    )
    records = pd.DataFrame(sampled.pop("chain_diagnostics"))
    complete = bool(
        records["error"].isna().all() and (records["completed_sweeps"] == nsteps).all()
    )
    liabilities = sampled["group_liability_draws"]
    cuts = sampled["threshold_draws"]
    summary = {}
    for group in range(model.ngroups):
        name = "root_liability" if group == model.root else f"liability[{group}]"
        fixed = group == model.root and model.root_fixed is not None
        summary[name] = _summarize(liabilities[:, :, group], fixed, complete)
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
    summary = pd.DataFrame.from_dict(summary, orient="index")
    summary.index.name = "quantity"
    converged = complete and bool(summary.status.isin(["fixed", "passed"]).all())
    message = (
        "All chains completed and sampling checks passed."
        if converged
        else "All chains completed; inspect R-hat and effective sample sizes."
        if complete
        else "One or more chains failed; inspect chain_diagnostics."
    )
    return PCMDiscreteThresholdMCMCFitResult(
        state_names=model.labels,
        trait_name=model.name,
        nobs=model.nobs,
        nobserved_groups=model.nobserved_groups,
        root_state=model.root_fixed,
        thresholds_input=None
        if model.free_thresholds
        else tuple(model.fixed_thresholds),
        priors=model.priors.copy(),
        node_groups=model.node_groups.copy(),
        root_group=model.root,
        sampler_settings=dict(
            nchains=int(nchains), nsteps=int(nsteps), burnin=int(burnin), thin=int(thin)
        ),
        chain_diagnostics=records,
        summary=summary,
        complete=complete,
        converged=converged,
        sampler_message=message,
        data_fingerprint=model.fingerprint,
        **sampled,
    )


@add_subpackage_method(PhyloCompAPI)
def fit_discrete_threshold_mcmc(
    tree,
    data,
    nstates,
    *,
    state_names=None,
    thresholds=None,
    root_state=None,
    priors=None,
    nchains=4,
    nsteps=10000,
    burnin=2000,
    thin=1,
    seed=None,
):
    """Sample a Brownian liability underlying one ordered categorical trait.

    Use this model when categories represent intervals of an unobserved
    continuous propensity, such as low/intermediate/high expression. Liability
    evolves by Brownian motion along each branch. This differs from a CTMC:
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
    state_names : sequence of int or str, optional
        Distinct labels in increasing liability order. Defaults to 0..nstates-1;
        order is never inferred alphabetically or from the observed sample.
    thresholds : sequence of float, optional
        Fixed nstates-1 finite, strictly increasing cut points in liability
        units, with the first exactly zero. A value equal to a cut belongs to
        the higher category: intervals are [lower, upper). None fixes the binary
        cut at zero; for more categories it estimates the remaining positive
        gaps. Diffusion is fixed to one to identify scale. Convert simulation
        cuts/root/liabilities by (value-first_cut)/sqrt(sigma2) before supplying
        arbitrary simulated parameters, with sigma2 > 0.
    root_state : float, optional
        Fixed root liability, not a category label. None estimates it under
        the proper Normal prior below. Known root categories can instead be
        included in data and combine with that continuous prior.
    priors : mapping, optional
        Proper independent priors: root_mean=0, root_sd=2 for root liability,
        log_gap_mean=0, log_gap_sd=1 for each free log gap. Means are finite;
        SDs must be positive and finite. Log-gap entries are scalars or vectors
        of length nstates-2. Gaps therefore have lognormal priors. Unrecognized
        keys are errors. Values for fixed quantities are recorded but inactive.
        Defaults are versioned as threshold-bm-v1. Priors are scientifically
        consequential, especially with rare/absent categories. If all branch
        durations are multiplied by b at fixed diffusion, multiply liabilities,
        cuts and root-prior mean/SD by sqrt(b), and add log(b)/2 to log-gap means
        to preserve the same categorical model. Defaults do not do this for you.
    nchains : int, default=4
        Independent chains with independent recorded seeds; at least two.
    nsteps : int, default=10000
        Total Gibbs sweeps per chain, including burnin. Updates include local
        liabilities, root/subtree translations and free log gaps, with no
        post-warmup adaptation. Chains run sequentially in this interface.
    burnin : int, default=2000
        Initial sweeps to discard. Must be nonnegative and less than nsteps.
    thin : int, default=1
        Save every thin-th post-burnin sweep, starting at burnin+1. At least
        twenty draws per chain must remain. This is only an input minimum;
        reliable inference generally needs far more effective samples.
        Thinning reduces storage, not computation, and is rarely necessary.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Simulation RNG contract. Integer seeds reproduce all chain streams;
        a supplied Generator advances in place. Inspect chain_seeds for replay.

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
    The model assumes one ordered character, BM liabilities, a known tree and
    error-free categories. It does not estimate diffusion jointly with cuts,
    fit OU liabilities, correlate several traits, or model misclassification.
    Check traces, ESS, prior sensitivity and predictive behavior before using
    ancestral probabilities. Longer chains cannot resolve weak identification.
    The threshold interpretation follows Revell (2014), doi:10.1111/evo.12300;
    rank-normalized diagnostics follow Vehtari et al. (2021),
    doi:10.1214/20-BA1221. Prior/root conventions need matching before comparison
    with another implementation.
    """
    model = ThresholdTreeModel(
        tree, data, nstates, state_names, thresholds, root_state, priors
    )
    return _fit(model, nchains, nsteps, burnin, thin, seed)


def _reuse_model(tree, data, nstates, state_names, thresholds, root_state, priors, fit):
    """Resolve fit configuration while rejecting explicit incompatible settings."""
    if not isinstance(fit, PCMDiscreteThresholdMCMCFitResult):
        raise ToytreeError("model_fit must be a PCMDiscreteThresholdMCMCFitResult.")
    if len(ordered_labels(nstates, state_names)) != len(fit.state_names):
        raise ToytreeError("model_fit conflicts with nstates.")
    if (
        state_names is not None
        and ordered_labels(nstates, state_names) != fit.state_names
    ):
        raise ToytreeError("model_fit conflicts with state_names order.")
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
        fit.state_names,
        fit.thresholds_input,
        fit.root_state,
        fit.priors,
    )
    if model.fingerprint != fit.data_fingerprint:
        raise ToytreeError(
            "model_fit tree, aligned observations or configuration differ."
        )
    return model


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_discrete_threshold(
    tree,
    data,
    nstates,
    *,
    state_names=None,
    thresholds=None,
    root_state=None,
    priors=None,
    nchains=4,
    nsteps=10000,
    burnin=2000,
    thin=1,
    seed=None,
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
    state_names, thresholds, root_state, priors : optional
        Ordered labels, fixed cuts, fixed root liability and proper root/log-gap
        priors. See the fitter for units, identifying constraints and defaults.
    nchains, nsteps, burnin, thin, seed : optional
        MCMC controls as in the fitter; ignored when model_fit is supplied.
    model_fit : PCMDiscreteThresholdMCMCFitResult, optional
        Reuse posterior samples without running chains. Default-valued optional
        configuration defers to this result; explicit conflicting values raise.
        A supplied priors mapping must resolve to the same full prior settings.
        Topology, lengths, identities, aligned observations and configuration
        must match the stored fingerprint. Incomplete results are rejected.
        Complete results that fail mixing checks warn and retain diagnostics.
    inplace : bool, default=False
        Also add output columns as node features on the supplied tree.

    Returns
    -------
    dict
        model_fit and node-indexed data with {trait}_anc (most probable category;
        ties select the first in declared order), {trait}_anc_posterior (tuple
        of category probabilities in state_names order), {trait}_anc_mcse
        (tuple of probability MCSEs using autocorrelation of each indicator),
        and {trait}_liability_mean, _liability_lower, _liability_upper (equal-tail
        95% credible interval in identified liability units). Extra
        probability_diagnostics is indexed by (node, state) with indicator
        R-hat/ESS/MCSE and an explicit status. A category unvisited by every chain
        has undefined MCSE, not an artificial zero; its probability estimate is
        still the empirical zero/one and may need longer sampling. Probabilities
        fixed by observations or a fixed root/cut have zero MCSE.

        Liabilities and cuts from the same draw determine its category. These
        probabilities integrate estimated root/cut uncertainty under the chosen
        priors; thresholding posterior mean liability is not equivalent.
        Results condition on the fixed tree and diffusion and any fixed inputs.
        Known categories can have uncertain within-interval liabilities. This
        method does not reconstruct branch histories or CTMC transition rates.
    """
    inplace = validate_bool(inplace, "inplace")
    if model_fit is None:
        model = ThresholdTreeModel(
            tree, data, nstates, state_names, thresholds, root_state, priors
        )
        model_fit = _fit(model, nchains, nsteps, burnin, thin, seed)
    else:
        model = _reuse_model(
            tree, data, nstates, state_names, thresholds, root_state, priors, model_fit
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
    draws = model_fit.group_liability_draws
    cuts = model_fit.threshold_draws
    groups = model.ngroups
    probabilities = np.empty((groups, model.nstates))
    errors = np.empty_like(probabilities)
    records = {}
    for group in range(groups):
        states = np.sum(draws[:, :, group, None] >= cuts, axis=2)
        fixed = (
            model.observed[group] >= 0
            or (
                group == model.root
                and model.root_fixed is not None
                and not model.free_thresholds
            )
            or (
                group == model.root
                and model.root_fixed is not None
                and model.root_fixed <= 0
            )
        )
        for index, label in enumerate(model.labels):
            indicator = (states == index).astype(float)
            indicator_fixed = fixed or (
                group == model.root and model.root_fixed is not None and index == 0
            )
            summary = _summarize(indicator, indicator_fixed, True)
            if not indicator_fixed and np.all(indicator == indicator.flat[0]):
                summary["status"] = "unvisited_or_unmoving"
            probabilities[group, index] = summary["mean"]
            errors[group, index] = summary["mcse_mean"]
            records[(group, label)] = summary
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
    if inplace:
        for column in frame:
            tree.set_node_data(column, frame[column], inplace=True)
    return dict(model_fit=model_fit, data=frame, probability_diagnostics=diagnostics)
