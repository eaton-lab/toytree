"""Private Metropolis sampling of threshold gaps with liabilities integrated out.

The target is the numerically integrated observation likelihood times the
existing proper Normal priors on log gaps. Conditional ancestral summaries
are retained separately from parameter draws; they are not liability draws.
No public PCM method, checkpoint format, or optional backend is added here.
"""

import copy
import time
from dataclasses import dataclass, field
from numbers import Integral

import numpy as np
import pandas as pd

from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_finite_float,
    validate_positive_int,
)
from toytree.pcm.src.threshold._threshold_model import (
    ThresholdTreeModel,
    cuts_from_log_gaps,
)
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _summarize
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold._threshold_adaptive import (
    adaptive_prune_threshold,
)
from validation.pcm_inference.research.threshold._threshold_pruning_bounds import (
    ObservationBound,
    observation_log_bound,
)
from validation.pcm_inference.research.threshold._threshold_sampler import (
    sampling_controls,
)

VERSION = "threshold-pruning-metropolis-v3"


@dataclass
class PruningThresholdPosterior:
    """Private parameter draws and posterior-averaged internal-node summaries.

    Arrays start with (chain, retained draw). Conditional arrays add original
    internal-node order, and probabilities add state_labels order. Means and
    variances are conditional liability moments, not joint latent draws.
    ancestral combines within-threshold and between-threshold uncertainty by
    the law of total variance. It reports no Gaussian credible interval.
    Incomplete chains retain their prefixes and NaN suffixes; summary and
    ancestral are withheld so a resource stop cannot appear as convergence.
    """

    state_labels: tuple
    nodes: tuple
    complete: bool
    converged: bool
    log_gap_draws: np.ndarray = field(repr=False)
    threshold_draws: np.ndarray = field(repr=False)
    log_likelihood_draws: np.ndarray = field(repr=False)
    conditional_means: np.ndarray = field(repr=False)
    conditional_variances: np.ndarray = field(repr=False)
    conditional_probabilities: np.ndarray = field(repr=False)
    summary: pd.DataFrame = field(repr=False)
    ancestral: pd.DataFrame = field(repr=False)
    chain_diagnostics: pd.DataFrame = field(repr=False)
    settings: dict = field(repr=False)
    chain_seeds: tuple = field(repr=False)
    sample_steps: np.ndarray = field(repr=False)
    seconds: float
    fingerprint: str = field(repr=False)

    def __repr__(self):
        return (
            f"PruningThresholdPosterior(nchains={len(self.chain_seeds)}, "
            f"ngaps={self.log_gap_draws.shape[-1]}, complete={self.complete}, "
            f"converged={self.converged})"
        )


def _log_prior(model, logs):
    """Return the Normal log density in log-gap coordinates, without a Jacobian."""
    sd = np.asarray(model.priors["log_gap_sd"])
    z = (logs - model.priors["log_gap_mean"]) / sd
    prior = -0.5 * np.sum(np.log(2 * np.pi) + 2 * np.log(sd) + z * z)
    if not np.isfinite(prior):
        raise ToytreeError("Log-gap prior density is not representable.")
    return float(prior)


class InnerIntegrationError(ToytreeError):
    """Unresolved integral with compact diagnostics, never its large grids."""

    def __init__(self, message, study, controls):
        super().__init__(message)
        self.integration = dict(
            status=study["status"],
            reason=study["reason"],
            seconds=study["seconds"],
            controls=dict(controls),
            evaluations=study["evaluations"].to_dict("records"),
        )


def _evaluate(model, logs, quadrature):
    """Evaluate one log-gap target, distinguishing zero support from failure."""
    cuts = cuts_from_log_gaps(logs)
    # All positive Brownian edges have full support. A fixed observed root
    # (possibly joined to tips by zero edges) is the only exact support test
    # still needed after the shared constructor validates the model.
    state = model.observed[model.root]
    if model.root_fixed is not None and state >= 0:
        if np.searchsorted(cuts, model.root_fixed, side="right") != state:
            return None
    fixed = copy.copy(model)
    fixed.free_thresholds = False
    fixed.fixed_thresholds = cuts
    study = adaptive_prune_threshold(fixed, **quadrature)
    if not study["stable"] or study["status"] != "converged":
        raise InnerIntegrationError(
            f"Inner integration unresolved: {study['reason']}", study, quadrature
        )
    fit = study["result"]
    if fit is None or not np.isfinite(fit.log_likelihood):
        raise InnerIntegrationError(
            "Inner integration returned nonfinite evidence.", study, quadrature
        )
    prior = _log_prior(model, logs)
    # Discard quadrature grids immediately. Only the current accepted state's
    # summaries are needed for future Metropolis decisions and retained draws.
    return dict(
        log_target=float(fit.log_likelihood + prior),
        log_likelihood=fit.log_likelihood,
        cuts=cuts,
        mean=fit.ancestral["mean"].to_numpy(),
        variance=fit.ancestral["sd"].to_numpy() ** 2,
        probabilities=np.asarray(fit.ancestral.probabilities.tolist()),
        evaluations=len(study["evaluations"]),
        largest_grid=fit.diagnostics["largest_grid"],
    )


def _ancestral(nodes, means, variances, probabilities):
    """Combine conditional distributions, including parameter uncertainty."""
    mean = means.mean(axis=(0, 1))
    within = variances.mean(axis=(0, 1))
    between = means.var(axis=(0, 1), ddof=0)
    return pd.DataFrame(
        dict(
            mean=mean,
            sd=np.sqrt(within + between),
            within_threshold_variance=within,
            between_threshold_variance=between,
            probabilities=list(map(tuple, probabilities.mean(axis=(0, 1)))),
        ),
        index=pd.Index(nodes, name="idx"),
    )


def sample_pruning_chains(
    model,
    *,
    nchains=4,
    nsteps=2000,
    burnin=500,
    thin=1,
    seed=None,
    proposal_scale=1.0,
    quadrature=None,
    max_seconds=None,
    max_draw_memory_mb=256.0,
):
    """Sample log gaps using private, fully marginalized Brownian likelihoods.

    Parameters
    ----------
    model : ThresholdTreeModel
        Validated model with at least three ordered states and estimated cuts.
        Alignment, missing/internal observations, exact zero-edge groups,
        state order, fixed diffusion one and first cut zero follow that model.
        A free root is integrated against its supplied proper Normal prior.
        The caller's model and tree are not modified.
    nchains, nsteps, burnin, thin : int
        Existing sampler conventions: nsteps includes burnin, at least two
        chains and 20 retained draws per chain. Four chains are recommended.
        Thinning changes storage, not the transition kernel.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Same RNG contract and independent uint64 chain-seed construction as
        the existing sampler. Generator inputs advance in place. Given a seed,
        runs are repeatable within the same numerical environment.
    proposal_scale : float
        Positive joint random-walk SD multiplier on each log-gap prior SD.
        One joint proposal updates all gaps per iteration. A bounded scalar
        multiplier adapts toward acceptance .3 during burnin only, then freezes.
    quadrature : dict, optional
        Keyword controls for adaptive_prune_threshold. Defaults use its accuracy
        gates with a 10-second inner budget. Every proposed likelihood must
        pass its own resolution, domain and tail checks unless an exact upper
        bound already proves rejection using the same Metropolis uniform. First
        use likelihood <= 1, then conservative single-observation Gaussian
        bounds that respect correlated tips, missing data and root treatment.
        The latter receives loglik_tolerance slack around the numerical decision.
        Unit-bound and observation-bound rejections are counted separately.
        Numerical failures stop the chain, retain the proposed/current gaps,
        acceptance comparison and attempted integrations, and are never silently
        treated as rejected proposals.
        This remains an approximate numerical posterior, not exact integration.
    max_seconds : float, optional
        Positive cooperative wall-clock limit per chain, checked between steps
        and passed into the inner integrator. One operation may overrun it.
        A stopped chain is incomplete even if some draws have been retained.
    max_draw_memory_mb : float
        Positive allocation limit for retained NumPy arrays in MiB, default 256.
        Does not include Python, model, summaries or quadrature work memory;
        the latter has a separate quadrature control. No OS memory cap is claimed.

    Returns
    -------
    PruningThresholdPosterior
        Log-gap/cumulative-cut draws; conditional internal-node probabilities,
        liability means/variances; posterior-averaged ancestral distributions;
        parameter R-hat/ESS/MCSE summaries and per-chain acceptance/work/stopping
        diagnostics. complete describes execution; converged additionally uses
        the existing R-hat<=1.01 and bulk/tail ESS>=400 parameter checks.
        Conditional means are not liability draws and cannot yield joint
        liability credible intervals or their sampling diagnostics. No terminal
        reconstruction, durable checkpoints, parallel chains, or public API
        option is implemented by this bounded research prototype.
    """
    started = time.perf_counter()
    if not isinstance(model, ThresholdTreeModel) or not model.free_thresholds:
        raise ToytreeError("Pruning sampling requires a model with estimated gaps.")
    memory = validate_finite_float(max_draw_memory_mb, "max_draw_memory_mb")
    # Preflight before sampling_controls constructs its retained-step array.
    # Otherwise an enormous draw request could allocate that array first.
    if all(
        isinstance(v, Integral) and not isinstance(v, (bool, np.bool_))
        for v in (nchains, nsteps, burnin, thin)
    ):
        if nchains > 0 and thin > 0 and 0 <= burnin < nsteps:
            count = (nsteps - burnin - 1) // thin + 1
            internal = max(1, model.tree.nnodes - model.tree.ntips)
            width = 2 * model.nstates - 2 + internal * (2 + model.nstates)
            if count * (8 * nchains * width + 8) > memory * 2**20:
                raise ToytreeError(
                    "Retained draws exceed max_draw_memory_mb; reduce storage."
                )
        if nsteps > np.iinfo(np.int64).max:
            raise ToytreeError("nsteps exceeds the supported integer range.")
    nchains, nsteps, burnin, thin, steps = sampling_controls(
        nchains, nsteps, burnin, thin
    )
    proposal_scale = validate_finite_float(proposal_scale, "proposal_scale")
    if proposal_scale <= 0 or memory <= 0:
        raise ToytreeError("proposal_scale and max_draw_memory_mb must be positive.")
    if max_seconds is not None:
        max_seconds = validate_finite_float(max_seconds, "max_seconds")
        if max_seconds <= 0:
            raise ToytreeError("max_seconds must be positive.")
    if quadrature is not None and not isinstance(quadrature, dict):
        raise ToytreeError("quadrature must be a dictionary of integration controls.")
    controls = dict(max_seconds=10.0)
    controls.update(quadrature or {})
    # Reject unknown keywords before allocating arrays or consuming an RNG.
    import inspect

    allowed = set(inspect.signature(adaptive_prune_threshold).parameters) - {"model"}
    if set(controls) - allowed:
        raise ToytreeError("Unknown quadrature control.")
    integer_keys = {
        "initial_order",
        "max_order",
        "max_evaluations",
        "max_points",
        "block_size",
    }
    for name, value in controls.items():
        controls[name] = (
            validate_positive_int(value, name)
            if name in integer_keys
            else validate_finite_float(value, name)
        )
        if controls[name] <= 0:
            raise ToytreeError(f"{name} must be positive.")
    if not 4 <= controls.get("initial_order", 6) < controls.get("max_order", 32):
        raise ToytreeError("Use 4 <= initial_order < max_order.")
    if controls.get("initial_tail_sd", 8.0) >= controls.get("max_tail_sd", 64.0):
        raise ToytreeError("max_tail_sd must exceed initial_tail_sd.")
    nodes = tuple(
        sorted(
            set(range(model.tree.ntips, model.tree.nnodes)) | {model.tree.nnodes - 1}
        )
    )
    g, a, k, draws = model.nstates - 2, len(nodes), model.nstates, len(steps)
    required = 8 * nchains * draws * (g + (k - 1) + 1 + a * (2 + k)) + steps.nbytes
    if required > memory * 2**20:
        raise ToytreeError("Retained draws exceed max_draw_memory_mb; reduce storage.")
    logs_out = np.full((nchains, draws, g), np.nan)
    cuts_out = np.full((nchains, draws, k - 1), np.nan)
    likelihoods = np.full((nchains, draws), np.nan)
    means = np.full((nchains, draws, a), np.nan)
    variances = np.full_like(means, np.nan)
    probabilities = np.full((nchains, draws, a, k), np.nan)
    seeds = tuple(
        int(s)
        for s in get_rng(seed).integers(
            0, np.iinfo(np.uint64).max, size=nchains, dtype=np.uint64
        )
    )
    # Marginal variances and observed groups do not change with proposed cuts.
    bound_geometry = ObservationBound.from_model(model)
    bound_slack = controls.get("loglik_tolerance", 1e-6)
    records = []
    for chain, chain_seed in enumerate(seeds):
        begin = time.perf_counter()
        deadline = np.inf if max_seconds is None else begin + max_seconds
        rng = np.random.default_rng(chain_seed)
        record = dict(
            chain=chain,
            completed_steps=0,
            retained=0,
            accepted=0,
            proposals=0,
            postburnin_accepted=0,
            postburnin_proposals=0,
            support_rejections=0,
            likelihood_bound_rejections=0,
            unit_bound_rejections=0,
            observation_bound_rejections=0,
            observation_bound_evaluations=0,
            target_evaluations=0,
            integration_calls=0,
            inner_evaluations=0,
            failed_inner_evaluations=0,
            largest_grid=0,
            error=None,
            failure=None,
            stopping_reason="completed",
        )
        log_scale = np.log(proposal_scale)
        context = {}

        def evaluate(logs):
            remaining = deadline - time.perf_counter()
            if remaining <= 0:
                raise ToytreeError("Per-chain max_seconds exhausted.")
            inner = dict(controls)
            inner["max_seconds"] = min(inner["max_seconds"], remaining)
            context["quadrature"] = inner
            record["target_evaluations"] += 1
            beginning = time.perf_counter()
            try:
                value = _evaluate(model, logs, inner)
            except InnerIntegrationError:
                record["integration_calls"] += 1
                raise
            finally:
                context["evaluation_seconds"] = time.perf_counter() - beginning
            if value is not None:
                record["integration_calls"] += 1
                record["inner_evaluations"] += value["evaluations"]
                record["largest_grid"] = max(
                    record["largest_grid"], value["largest_grid"]
                )
            return value

        try:
            for _ in range(100):
                logs = rng.normal(
                    model.priors["log_gap_mean"], model.priors["log_gap_sd"]
                )
                context = dict(
                    stage="initialization",
                    step=0,
                    proposed_log_gaps=logs.tolist(),
                    current_log_gaps=None,
                    current_log_target=None,
                    log_uniform=None,
                )
                current = evaluate(logs)
                if current is not None:
                    break
            else:
                raise ToytreeError(
                    "Could not initialize within fixed-root observation support."
                )
            save_index = 0
            for step in range(1, nsteps + 1):
                # A between-step deadline has no unevaluated proposed state.
                context = dict(
                    stage="between_proposals",
                    step=step,
                    proposed_log_gaps=None,
                    current_log_gaps=logs.tolist(),
                    current_log_target=current["log_target"],
                    log_uniform=None,
                )
                if time.perf_counter() >= deadline:
                    raise ToytreeError("Per-chain max_seconds exhausted.")
                candidate_logs = logs + np.exp(log_scale) * np.asarray(
                    model.priors["log_gap_sd"]
                ) * rng.normal(size=g)
                # Draw the Metropolis uniform before expensive integration.
                # P(observations | gaps) <= 1, so prior(candidate) bounds its
                # target density. If even that bound loses, rejection is exact.
                # This does not classify a numerical failure as zero likelihood:
                # every proposal not rejected by this proof must be resolved.
                uniform = rng.random()
                log_uniform = -np.inf if uniform == 0 else np.log(uniform)
                context.update(
                    stage="proposal",
                    proposed_log_gaps=candidate_logs.tolist(),
                    log_uniform=float(log_uniform),
                    uniform=float(uniform),
                )
                prior = _log_prior(model, candidate_logs)
                upper_ratio = prior - current["log_target"]
                context.update(
                    prior_log_density=prior, unit_log_upper_ratio=upper_ratio
                )
                bound_rejection = log_uniform >= upper_ratio
                support_rejection = False
                if bound_rejection:
                    record["unit_bound_rejections"] += 1
                else:
                    cuts = cuts_from_log_gaps(candidate_logs)
                    log_bound, witness = observation_log_bound(cuts, bound_geometry)
                    record["observation_bound_evaluations"] += 1
                    context.update(
                        observation_log_bound=log_bound,
                        bound_group=witness,
                        bound_slack=bound_slack,
                        observation_log_upper_ratio=upper_ratio
                        + log_bound
                        + bound_slack,
                    )
                    # Only a contradictory point observation has exact zero
                    # support. Finite rare-event bounds stay finite in log units.
                    support_rejection = np.isneginf(log_bound)
                    bound_rejection = not support_rejection and (
                        log_uniform >= upper_ratio + log_bound + bound_slack
                    )
                    if bound_rejection:
                        record["observation_bound_rejections"] += 1
                if bound_rejection or support_rejection:
                    candidate, accepted = None, False
                    record["likelihood_bound_rejections"] += int(bound_rejection)
                    record["support_rejections"] += int(support_rejection)
                else:
                    candidate = evaluate(candidate_logs)
                    accepted = candidate is not None and log_uniform < min(
                        0.0, candidate["log_target"] - current["log_target"]
                    )
                    if candidate is None:
                        record["support_rejections"] += 1
                record["proposals"] += 1
                if accepted:
                    logs, current = candidate_logs, candidate
                    record["accepted"] += 1
                if step <= burnin:
                    log_scale = np.clip(
                        log_scale + 0.5 / np.sqrt(step + 10) * (accepted - 0.3),
                        np.log(0.05),
                        np.log(5.0),
                    )
                else:
                    record["postburnin_proposals"] += 1
                    record["postburnin_accepted"] += int(accepted)
                record["completed_steps"] = step
                if save_index < draws and step == steps[save_index]:
                    index = chain, save_index
                    logs_out[index], cuts_out[index] = logs, current["cuts"]
                    likelihoods[index] = current["log_likelihood"]
                    means[index], variances[index] = (
                        current["mean"],
                        current["variance"],
                    )
                    probabilities[index] = current["probabilities"]
                    save_index += 1
                    record["retained"] = save_index
        except ToytreeError as exc:
            # Keep the exact attempted state and MH comparison for an offline
            # audit. Initialization and between-step stops remain distinguishable.
            failure = dict(context, chain_seed=chain_seed, error=str(exc))
            integration = getattr(exc, "integration", None)
            if integration is not None:
                failure["integration"] = integration
                record["failed_inner_evaluations"] += len(integration["evaluations"])
            record.update(
                error=str(exc),
                failure=failure,
                stopping_reason="numerical_or_budget_failure",
            )
        record.update(
            seconds=time.perf_counter() - begin,
            final_proposal_scale=float(np.exp(log_scale)),
        )
        records.append(record)
    complete = all(
        r["completed_steps"] == nsteps and r["error"] is None for r in records
    )
    summary = {
        f"log_gap[{i}]": _summarize(logs_out[:, :, i], False, complete)
        for i in range(g)
    }
    summary.update(
        {
            f"threshold[{i}]": _summarize(cuts_out[:, :, i], i == 0, complete)
            for i in range(k - 1)
        }
    )
    summary = pd.DataFrame.from_dict(summary, orient="index")
    summary.index.name = "quantity"
    ancestral = (
        _ancestral(nodes, means, variances, probabilities)
        if complete
        else pd.DataFrame()
    )
    return PruningThresholdPosterior(
        model.labels,
        nodes,
        complete,
        complete and bool(summary.status.isin(["fixed", "passed"]).all()),
        logs_out,
        cuts_out,
        likelihoods,
        means,
        variances,
        probabilities,
        summary,
        ancestral,
        pd.DataFrame(records),
        dict(
            version=VERSION,
            rejection_bound="unit then single-observation Gaussian envelopes",
            nchains=nchains,
            nsteps=nsteps,
            burnin=burnin,
            thin=thin,
            proposal_scale=proposal_scale,
            quadrature=controls,
            max_seconds=max_seconds,
            retained_array_bytes=required,
        ),
        seeds,
        steps,
        time.perf_counter() - started,
        model.fingerprint,
    )
