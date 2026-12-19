"""Private fixed-cut Brownian threshold likelihood and ancestral quadrature.

Upward messages integrate each child given its parent. Downward messages carry
all observations outside a clade. Their product gives ancestral marginal
liability densities. Terminal categories are integrated analytically; internal
integrals use Gauss–Legendre rules split at every cut, including observations on
internal/zero-edge groups. The root is either a point or its existing proper
Normal prior. Diffusion remains one and the first cut remains zero.

This research engine does not fit thresholds, run MCMC, or export a public PCM
method. Finite quadrature is an approximation. Use refinement_study to separate
grid-resolution evidence from domain-expansion evidence. Prior Gaussian tails
bound absolute truncation error in evidence, not quadrature error. An evidence-
scaled bound below is a diagnostic proxy until the evidence is itself accurate.
The pruning framework follows Hiscott et al. (2016), doi:10.1093/gbe/evw064;
this implementation uses cut-split Gauss–Legendre rules rather than Simpson's.
"""

import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.special import log_ndtr, logsumexp, roots_legendre

from toytree.pcm.src._shared.validation import (
    validate_bool,
    validate_finite_float,
    validate_positive_int,
)
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_probabilities import log_normal_interval
from toytree.utils import ToytreeError

VERSION = "threshold-pruning-legendre-v1"

# Four-point integration is enough for the explicitly narrow intervals below.
# Build the rule once; terminal observations reuse it on every parent grid.
_NARROW_NODES, _NARROW_WEIGHTS = roots_legendre(4)


def _conditional_interval(lower, upper, mean, sd):
    """Log Gaussian interval mass without losing its width during centering.

    The standard interval helper handles ordinary/tail intervals. For a tiny
    observed category, subtracting the parent mean independently from each cut
    can round away a meaningful fraction of its width. Preserve that width in
    the original liability units, then integrate around the standardized center.
    This evaluates the same Gaussian probability, without mass clipping.
    """
    result = log_normal_interval((lower - mean) / sd, (upper - mean) / sd)
    if not np.isfinite(lower) or not np.isfinite(upper):
        return result
    width = (upper - lower) / sd
    center = (lower + (upper - lower) / 2 - mean) / sd
    narrow = (width > 0) & (width * (1 + np.abs(center)) < 1e-3)
    if np.any(narrow):
        z = center[narrow, None] + 0.5 * width * _NARROW_NODES
        result[narrow] = (
            np.log(width)
            - np.log(2)
            - 0.5 * np.log(2 * np.pi)
            + logsumexp(-0.5 * z * z + np.log(_NARROW_WEIGHTS), axis=-1)
        )
    return result


@dataclass
class ThresholdPruningResult:
    """One numerical evaluation, with no automatic claim of convergence.

    log_likelihood is the log probability of observations conditional on fixed
    cuts, tree, diffusion and root settings. A free root is integrated against
    its proper Normal prior; no threshold prior enters this fixed-cut likelihood.
    ancestral is indexed by original internal node indices, including the root
    of a one-node tree. Zero-connected nodes map to one group through node_groups.
    It contains category probabilities in state_labels order, liability mean/SD,
    and the quadrature normalization residual. These are posterior distributions
    conditional on fixed model inputs, without model-parameter uncertainty.

    grids, weights and log_densities are keyed by contracted internal group.
    Weights integrate density with respect to liability. A fixed root instead
    has a single point of mass one, flagged by point_groups. Terminal nodes are
    marginalized analytically and have no reconstructed density grid here.
    With reconstruct=False these mappings and ancestral are empty.

    diagnostics retains tail bounds and kernel-mass checks. They are not certified
    total error bounds. Call refinement_study and inspect all failed checks before
    interpreting an evaluation. No randomness, chain diagnostics or fitted-model
    AIC is produced. Numerical inability to resolve support raises ToytreeError.
    """

    log_likelihood: float
    state_labels: tuple
    node_groups: np.ndarray = field(repr=False)
    ancestral: pd.DataFrame = field(repr=False)
    grids: dict = field(repr=False)
    weights: dict = field(repr=False)
    log_densities: dict = field(repr=False)
    point_groups: tuple
    diagnostics: dict


def _geometry(model, order, tail_sd, max_points):
    """Construct finite prior-marginal domains and cut-split integration rules."""
    root = model.root
    mean = model.priors["root_mean"] if model.root_fixed is None else model.root_fixed
    variance = np.zeros(model.ngroups)
    variance[root] = model.priors["root_sd"] ** 2 if model.root_fixed is None else 0.0
    retained = [g for g in model.preorder if g == root or model.children[g]]
    for g in model.preorder:
        if g != root:
            variance[g] = variance[model.parent[g]] + model.incoming_time[g]
    if not np.isfinite(variance).all():
        raise ToytreeError("Prior liability variance overflows; rescale branch units.")
    observed_lo, observed_hi = model.intervals(model.fixed_thresholds)
    rule_x, rule_w = roots_legendre(order)
    grids, weights, intervals, labels = {}, {}, {}, {}
    for g in retained:
        if g == root and model.root_fixed is not None:
            grids[g], weights[g] = np.array([mean]), np.ones(1)
            intervals[g] = (mean, mean)
            labels[g] = np.searchsorted(model.fixed_thresholds, grids[g], side="right")
            continue
        sd = np.sqrt(variance[g])
        lo = max(mean - tail_sd * sd, observed_lo[g])
        hi = min(mean + tail_sd * sd, observed_hi[g])
        if not np.isfinite([lo, hi]).all() or lo >= hi:
            raise ToytreeError(
                "Quadrature domain misses observed support; "
                "expand tail_sd or rescale units."
            )
        cuts = model.fixed_thresholds
        edges = np.r_[lo, cuts[(cuts > lo) & (cuts < hi)], hi]
        if (len(edges) - 1) * order > max_points:
            raise ToytreeError(
                "Quadrature exceeds max_points per internal group; "
                "reduce order or increase the explicit budget."
            )
        half = (edges[1:] - edges[:-1]) / 2
        grid = edges[:-1, None] + half[:, None] * (rule_x + 1)
        weight = half[:, None] * rule_w
        if (
            np.any(weight <= 0)
            or not np.isfinite(grid).all()
            or np.any(np.diff(grid.ravel()) <= 0)
        ):
            raise ToytreeError(
                "Quadrature points cannot be represented distinctly; "
                "rescale liability units."
            )
        grids[g], weights[g] = grid.ravel(), weight.ravel()
        intervals[g] = (lo, hi)
        labels[g] = np.searchsorted(cuts, grids[g], side="right")
    return retained, grids, weights, intervals, labels, mean, variance


def _log_kernel(parent, child, duration):
    """Brownian conditional density; never normalize rows to hide grid error."""
    z = (child[None, :] - parent[:, None]) / np.sqrt(duration)
    with np.errstate(over="ignore"):
        return -0.5 * (np.log(2 * np.pi) + np.log(duration) + z * z)


def _up_integral(parent, child, duration, log_values, block_size):
    """Integrate over child coordinates with bounded temporary matrix memory."""
    result = np.empty(len(parent))
    for start in range(0, len(parent), block_size):
        stop = min(start + block_size, len(parent))
        kernel = _log_kernel(parent[start:stop], child, duration)
        result[start:stop] = logsumexp(kernel + log_values[None, :], axis=1)
    return result


def _down_integral(parent, child, duration, log_values, block_size):
    """Integrate over parent coordinates, preserving the forward BM density."""
    result = np.empty(len(child))
    for start in range(0, len(child), block_size):
        stop = min(start + block_size, len(child))
        kernel = _log_kernel(parent, child[start:stop], duration)
        result[start:stop] = logsumexp(kernel + log_values[:, None], axis=0)
    return result


def prune_threshold(
    model,
    *,
    order=64,
    tail_sd=8.0,
    reconstruct=True,
    block_size=128,
    max_points=4096,
    _quadrature=None,
):
    """Evaluate a fixed-cut model with deterministic liability quadrature.

    Parameters
    ----------
    model : ThresholdTreeModel
        Existing validated tree, labeled observations, root and prior settings.
        All cuts must be fixed (binary defaults to its sole fixed cut at zero).
        Alignment, missingness and zero-edge contraction follow this model;
        negative/nonfinite branches and conflicting observations are rejected.
    order : int, default=64
        Gauss–Legendre points per cut-delimited interval, at least four. This
        controls resolution independently of tail_sd; it is not an error target.
    tail_sd : float, default=8
        Positive half-width in prior marginal standard deviations at each internal
        group. Domains are centered on the root prior mean or fixed root value,
        then intersected with any observed category. No posterior-tail guarantee
        follows from a small unconditional prior-tail probability alone.
    reconstruct : bool, default=True
        Calculate marginal densities and category probabilities for ancestors.
        False evaluates likelihood only and avoids the downward reconstruction.
    block_size : int, default=128
        Maximum rows/columns per temporary transition matrix block. Memory is
        O(sum grid sizes + block_size * largest grid), not all edge matrices.
    _quadrature : object, optional
        Private numerical strategy used by the adaptive research wrapper.
        Omit to retain the original dense cut-split integration.
    max_points : int, default=4096
        Explicit maximum points per internal group, including all cut intervals.
        Exceeding the budget raises; the rule is never silently coarsened.

    Returns
    -------
    ThresholdPruningResult
        Approximate observed log likelihood, conditional ancestral distributions
        and numerical diagnostics. Terminal observation integrals are analytic.
        No quadrature stability flag is inferred from a single resolution.
    """
    started = time.perf_counter()
    if not isinstance(model, ThresholdTreeModel) or model.free_thresholds:
        raise ToytreeError(
            "Pruning requires a ThresholdTreeModel with fixed thresholds."
        )
    order = validate_positive_int(order, "order")
    if order < 4:
        raise ToytreeError("order must be at least four.")
    tail_sd = validate_finite_float(tail_sd, "tail_sd")
    if tail_sd <= 0:
        raise ToytreeError("tail_sd must be positive.")
    reconstruct = validate_bool(reconstruct, "reconstruct")
    block_size = validate_positive_int(block_size, "block_size")
    max_points = validate_positive_int(max_points, "max_points")
    geometry = _geometry if _quadrature is None else _quadrature.geometry
    up_integral = _up_integral if _quadrature is None else _quadrature.up
    down_integral = _down_integral if _quadrature is None else _quadrature.down
    checkpoint = (lambda: None) if _quadrature is None else _quadrature.checkpoint
    retained, grids, weights, intervals, labels, mean, variance = geometry(
        model, order, tail_sd, max_points
    )
    log_weights = {g: np.log(w) for g, w in weights.items()}
    # Each upward message is evaluated on the PARENT grid. Child clade values
    # live on its own grid. Log arithmetic handles products on large polytomies.
    up, clade = {}, {}
    bounds = np.r_[-np.inf, model.fixed_thresholds, np.inf]
    kernel_error = 0.0
    for g in model.preorder[::-1]:
        checkpoint()
        if g not in grids:
            parent = model.parent[g]
            state = model.observed[g]
            if state < 0:
                up[g] = np.zeros(len(grids[parent]))
            else:
                up[g] = _conditional_interval(
                    bounds[state],
                    bounds[state + 1],
                    grids[parent],
                    np.sqrt(model.incoming_time[g]),
                )
            continue
        clade[g] = sum(
            (up[c] for c in model.children[g]), start=np.zeros(len(grids[g]))
        )
        if g == model.root:
            continue
        parent, duration = model.parent[g], model.incoming_time[g]
        up[g] = up_integral(
            grids[parent], grids[g], duration, clade[g] + log_weights[g], block_size
        )
        # A separate constant-integrand check detects poorly resolved narrow
        # Gaussian kernels. It never repairs or renormalizes a transition row.
        numerical_mass = up_integral(
            grids[parent], grids[g], duration, log_weights[g], block_size
        )
        lo, hi = intervals[g]
        expected_mass = _conditional_interval(
            lo,
            hi,
            grids[parent],
            np.sqrt(duration),
        )
        with np.errstate(over="ignore"):
            difference = np.abs(np.exp(numerical_mass) - np.exp(expected_mass))
        kernel_error = max(kernel_error, float(np.max(difference)))
    root = model.root
    if model.root_fixed is None:
        prior = -0.5 * (
            np.log(2 * np.pi)
            + np.log(variance[root])
            + ((grids[root] - mean) / np.sqrt(variance[root])) ** 2
        )
    else:
        prior = np.zeros(1)
    log_likelihood = float(logsumexp(prior + clade[root] + log_weights[root]))
    if not np.isfinite(log_likelihood):
        raise ToytreeError(
            "Quadrature has no finite evidence; expand/refine its domain "
            "or inspect support and units."
        )
    # Every truncated coordinate has its known unconditional Gaussian marginal.
    # A union bound controls lost PRIOR mass, even though coordinates correlate.
    truncated = len(retained) - int(model.root_fixed is not None)
    log_tail = (
        float(np.log(2 * truncated) + log_ndtr(-tail_sd)) if truncated else -np.inf
    )
    diagnostics = dict(
        version=VERSION,
        order=order,
        tail_sd=tail_sd,
        internal_groups=len(retained),
        largest_grid=max(map(len, grids.values())),
        grid_points=sum(map(len, grids.values())),
        max_kernel_mass_error=kernel_error,
        log_prior_tail_bound=log_tail,
        log_relative_tail_proxy=log_tail - log_likelihood,
        evidence_exceeds_one=log_likelihood > 1e-10,
        stable=None,
    )
    if _quadrature is not None:
        diagnostics.update(_quadrature.diagnostics(log_likelihood, log_tail))
    if not reconstruct:
        diagnostics["seconds"] = time.perf_counter() - started
        return ThresholdPruningResult(
            log_likelihood,
            model.labels,
            model.node_groups.copy(),
            pd.DataFrame(),
            {},
            {},
            {},
            (),
            diagnostics,
        )

    outside, densities, rows = {root: prior}, {}, {}
    for g in retained:
        checkpoint()
        posterior = outside[g] + clade[g] - log_likelihood
        log_mass = posterior + log_weights[g]
        residual = float(logsumexp(log_mass))
        # Normalize marginal summaries for rounding only; retain the residual
        # explicitly so algebraic message inconsistencies cannot disappear.
        mass = np.exp(log_mass - residual)
        densities[g] = posterior - residual
        probabilities = np.bincount(labels[g], weights=mass, minlength=model.nstates)
        average = float(np.dot(mass, grids[g]))
        # Standardize before squaring: a representable prior variance can
        # still have tail coordinates whose raw squares overflow.
        prior_scale = np.sqrt(variance[g]) if variance[g] else 1.0
        deviation = (grids[g] - average) / prior_scale
        sd = float(prior_scale * np.sqrt(np.dot(mass, deviation * deviation)))
        rows[g] = dict(
            probabilities=tuple(probabilities),
            mean=average,
            sd=sd,
            log_normalization_residual=residual,
        )
        children = model.children[g]
        # Prefix/suffix sums omit one child's message without -inf subtraction,
        # and remain linear in the degree of a large polytomy.
        prefix = [outside[g]]
        for child in children:
            prefix.append(prefix[-1] + up[child])
        suffix = np.zeros(len(grids[g]))
        for index in range(len(children) - 1, -1, -1):
            child = children[index]
            if child in grids:
                outside[child] = down_integral(
                    grids[g],
                    grids[child],
                    model.incoming_time[child],
                    prefix[index] + suffix + log_weights[g],
                    block_size,
                )
            suffix = suffix + up[child]
    ancestors = sorted(
        set(range(model.tree.ntips, model.tree.nnodes)) | {model.tree.nnodes - 1}
    )
    frame = pd.DataFrame.from_dict(
        {n: rows[model.node_groups[n]] for n in ancestors}, orient="index"
    )
    frame.index.name = "node"
    frame.attrs["state_labels"] = model.labels
    frame.attrs["conditioning"] = "fixed tree, diffusion, thresholds and root settings"
    diagnostics["max_normalization_residual"] = float(
        frame.log_normalization_residual.abs().max()
    )
    diagnostics["seconds"] = time.perf_counter() - started
    return ThresholdPruningResult(
        log_likelihood,
        model.labels,
        model.node_groups.copy(),
        frame,
        grids,
        weights,
        densities,
        (root,) if model.root_fixed is not None else (),
        diagnostics,
    )


def refinement_study(
    model,
    *,
    orders=(32, 64, 128),
    tail_sds=(8.0, 10.0),
    loglik_tolerance=1e-6,
    probability_tolerance=1e-6,
    moment_tolerance=1e-5,
    tail_tolerance=1e-6,
    **kwargs,
):
    """Compare resolution within domains, then compare the resolved domains.

    Returns result (largest domain/order), evaluations (inspectable scalar table)
    and stable. All controls refer to absolute differences except moments, scaled
    by each node's prior marginal SD (one for a fixed root). Requires two or more
    increasing orders and domain widths. The last two resolutions in EVERY domain
    must agree in log likelihood, category probabilities and scaled mean/SD. Then
    the last two domains must agree. Kernel mass errors and the evidence-scaled
    prior-tail proxy must also pass. Earlier failures remain in evaluations.
    These are conservative numerical diagnostics, not a certified total-error
    bound or a proof of stability under every further refinement. A failed or
    budget-exhausted evaluation is retained; no inaccurate result is promoted.
    """
    if not isinstance(model, ThresholdTreeModel) or model.free_thresholds:
        raise ToytreeError("Refinement requires a fixed-threshold model.")
    orders = tuple(validate_positive_int(v, "order") for v in orders)
    tails = tuple(validate_finite_float(v, "tail_sd") for v in tail_sds)
    if (
        len(orders) < 2
        or any(v < 4 for v in orders)
        or any(v <= 0 for v in tails)
        or len(tails) < 2
        or any(b <= a for a, b in zip(orders, orders[1:]))
        or any(b <= a for a, b in zip(tails, tails[1:]))
    ):
        raise ToytreeError("Use at least two strictly increasing orders and tail_sds.")
    tolerances = [
        validate_finite_float(v, "tolerance")
        for v in (
            loglik_tolerance,
            probability_tolerance,
            moment_tolerance,
            tail_tolerance,
        )
    ]
    if any(v <= 0 for v in tolerances):
        raise ToytreeError("All refinement tolerances must be positive.")
    if kwargs.get("reconstruct", True) is not True:
        raise ToytreeError("Refinement checks require ancestral reconstruction.")
    variance = np.zeros(model.ngroups)
    variance[model.root] = (
        model.priors["root_sd"] ** 2 if model.root_fixed is None else 0
    )
    for g in model.preorder:
        if g != model.root:
            variance[g] = variance[model.parent[g]] + model.incoming_time[g]

    def compare(a, b):
        if a is None or b is None:
            return dict(
                loglik_change=np.nan,
                probability_change=np.nan,
                moment_change=np.nan,
                passed=False,
            )
        scale = np.sqrt(variance[model.node_groups[a.ancestral.index]])
        scale = np.where(scale > 0, scale, 1.0)
        changes = dict(
            loglik_change=abs(a.log_likelihood - b.log_likelihood),
            probability_change=float(
                np.max(
                    np.abs(
                        np.array(a.ancestral.probabilities.tolist())
                        - np.array(b.ancestral.probabilities.tolist())
                    )
                )
            ),
            moment_change=float(
                np.max(
                    np.abs(
                        a.ancestral[["mean", "sd"]].to_numpy()
                        - b.ancestral[["mean", "sd"]].to_numpy()
                    )
                    / scale[:, None]
                )
            ),
        )
        changes["passed"] = all(
            changes[k] <= v for k, v in zip(changes, tolerances[:3])
        )
        return changes

    records, finals, domain_ok = [], [], []
    for tail in tails:
        previous, final_change = None, None
        for order in orders:
            try:
                result = prune_threshold(model, order=order, tail_sd=tail, **kwargs)
                error = None
            except ToytreeError as exc:
                result, error = None, str(exc)
            change = compare(previous, result)
            records.append(
                {
                    "order": order,
                    "tail_sd": tail,
                    "error": error,
                    "log_likelihood": result.log_likelihood if result else np.nan,
                    **(result.diagnostics if result else {}),
                    **change,
                }
            )
            previous, final_change = result, change
        finals.append(previous)
        domain_ok.append(
            final_change["passed"]
            and previous is not None
            and previous.diagnostics["max_kernel_mass_error"] <= loglik_tolerance
            and not previous.diagnostics["evidence_exceeds_one"]
            and previous.diagnostics["max_normalization_residual"] <= 1e-10
        )
    domain_change = compare(finals[-2], finals[-1])
    final = finals[-1]
    stable = bool(
        final is not None
        and all(domain_ok)
        and domain_change["passed"]
        and final.diagnostics["max_kernel_mass_error"] <= loglik_tolerance
        and final.diagnostics["log_relative_tail_proxy"] <= np.log(tail_tolerance)
        and not final.diagnostics["evidence_exceeds_one"]
    )
    if final:
        final.diagnostics.update(stable=stable, domain_change=domain_change)
    return dict(
        result=final,
        evaluations=pd.DataFrame(records),
        stable=stable,
        domain_change=domain_change,
    )
