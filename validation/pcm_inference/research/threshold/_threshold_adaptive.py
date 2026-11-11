"""Private, budgeted adaptive integration of fixed-cut Brownian liabilities.

Composite Gauss–Legendre panels follow local conditional Gaussian scales.
Gaussian bands avoid dense all-pairs transitions. Their omitted probability
is accounted for alongside finite-coordinate domains. No transition rows are
renormalized, and a positive edge is never replaced by a zero edge.
"""

import time
from dataclasses import replace

import numpy as np
import pandas as pd
from scipy.special import log_ndtr, logsumexp, ndtri_exp, roots_legendre

from toytree.pcm.src._shared.validation import validate_finite_float, validate_positive_int
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold._threshold_pruning import (
    prune_threshold,
)

VERSION = "threshold-adaptive-composite-v3"


class QuadratureBudgetError(ToytreeError):
    """An explicit numerical work limit was reached, not a statistical failure."""


def _prior_variances(model):
    """Compute marginal scales without a dense covariance matrix."""
    variance = np.zeros(model.ngroups)
    variance[model.root] = (
        model.priors["root_sd"] ** 2 if model.root_fixed is None else 0.0
    )
    for g in model.preorder:
        if g != model.root:
            variance[g] = variance[model.parent[g]] + model.incoming_time[g]
    if not np.isfinite(variance).all():
        raise ToytreeError("Prior liability variance overflows; rescale branch units.")
    return variance


def _local_scales(model, variance):
    """Bound local curvature using incident edges and informative terminals.

    The reciprocal precision is evaluated relative to the shortest incident time,
    avoiding overflow from inverse tiny durations. A missing terminal contributes
    the constant one and does not require extra parent-grid resolution.
    """
    scales = np.empty(model.ngroups)
    for g in model.preorder:
        times = []
        if g != model.root:
            times.append(model.incoming_time[g])
        elif model.root_fixed is None:
            times.append(variance[g])
        times.extend(
            model.incoming_time[c]
            for c in model.children[g]
            if model.children[c] or model.observed[c] >= 0
        )
        if times:
            shortest = min(times)
            scales[g] = np.sqrt(shortest) / np.sqrt(sum(shortest / t for t in times))
        else:
            scales[g] = np.sqrt(variance[g]) if variance[g] else 1.0
    return scales


class _CompositeRule:
    """One fixed-domain evaluation with cooperative time and array-work limits."""

    def __init__(
        self,
        *,
        panel_width,
        radius,
        deadline,
        max_memory_mb,
        reserve_bytes=0,
        block_size=128,
        sparse=True,
    ):
        self.panel_width = panel_width
        self.radius = radius
        self.deadline = deadline
        self.memory_bytes = max_memory_mb * 2**20
        self.reserve_bytes = reserve_bytes
        self.block_size = block_size
        self.sparse = sparse
        self.estimated_bytes = 0
        self.pairs = 0
        self.dense_pairs = 0

    def checkpoint(self):
        """Check a cooperative deadline between nodes and bounded matrix blocks."""
        if time.perf_counter() >= self.deadline:
            raise QuadratureBudgetError("max_seconds exhausted")

    def geometry(self, model, order, tail_sd, max_points):
        """Count panels and check budgets before allocating integration arrays."""
        self.checkpoint()
        variance = _prior_variances(model)
        scales = _local_scales(model, variance)
        mean = (
            model.priors["root_mean"] if model.root_fixed is None else model.root_fixed
        )
        retained = [g for g in model.preorder if g == model.root or model.children[g]]
        self.internal_edges = len(retained) - 1
        observed_lo, observed_hi = model.intervals(model.fixed_thresholds)
        cuts = model.fixed_thresholds
        plans, sizes, intervals = {}, {}, {}
        for g in retained:
            self.checkpoint()
            if g == model.root and model.root_fixed is not None:
                sizes[g], intervals[g] = 1, (mean, mean)
                continue
            lo = max(mean - tail_sd * np.sqrt(variance[g]), observed_lo[g])
            hi = min(mean + tail_sd * np.sqrt(variance[g]), observed_hi[g])
            if not np.isfinite([lo, hi]).all() or lo >= hi:
                raise ToytreeError("Quadrature domain misses observed support.")
            edges = np.r_[lo, cuts[(cuts > lo) & (cuts < hi)], hi]
            # Work in local-SD units before taking a ceiling; reject enormous
            # requests before converting them to integer panel counts.
            counts = np.maximum(
                1.0, np.ceil(np.diff(edges) / scales[g] / self.panel_width)
            )
            if not np.isfinite(counts).all() or counts.sum() * order > max_points:
                raise QuadratureBudgetError("max_points per internal group exhausted")
            plans[g] = (edges, counts.astype(int))
            sizes[g], intervals[g] = int(counts.sum()) * order, (lo, hi)

        # Include parent-grid messages (also at terminal children), prefix sums,
        # temporary matrix arrays, and the caller's previously retained result.
        # This is an array-work reservation, not an OS resident-memory limit.
        points = sum(sizes.values())
        parent_points = sum(len(model.children[g]) * sizes[g] for g in retained)
        prefix_points = max(len(model.children[g]) * sizes[g] for g in retained)
        temporary = 96 * self.block_size * max(sizes.values())
        self.estimated_bytes = (
            80 * points
            + 16 * parent_points
            + 16 * prefix_points
            + temporary
            + self.reserve_bytes
        )
        if self.estimated_bytes > self.memory_bytes:
            raise QuadratureBudgetError("max_memory_mb array-work budget exhausted")

        rule_x, rule_w = roots_legendre(order)
        grids, weights, labels = {}, {}, {}
        for g in retained:
            self.checkpoint()
            if g not in plans:
                grids[g], weights[g] = np.array([mean]), np.ones(1)
            else:
                edges, counts = plans[g]
                boundaries = np.concatenate(
                    [
                        np.linspace(a, b, n + 1)[:-1]
                        for a, b, n in zip(edges[:-1], edges[1:], counts)
                    ]
                    + [edges[-1:]]
                )
                half = np.diff(boundaries) / 2
                grids[g] = (
                    boundaries[:-1, None] + half[:, None] * (rule_x + 1)
                ).ravel()
                weights[g] = (half[:, None] * rule_w).ravel()
                if (
                    np.any(weights[g] <= 0)
                    or not np.isfinite(grids[g]).all()
                    or np.any(np.diff(grids[g]) <= 0)
                ):
                    raise ToytreeError(
                        "Unrepresentable quadrature grid; rescale units."
                    )
            labels[g] = np.searchsorted(cuts, grids[g], side="right")
        return retained, grids, weights, intervals, labels, mean, variance

    def _integrate(self, target, source, duration, values, block_size):
        """Integrate a symmetric BM kernel in log space on a ragged Gaussian band."""
        result = np.empty(len(target))
        sd = np.sqrt(duration)
        constant = -0.5 * (np.log(2 * np.pi) + np.log(duration))
        for start in range(0, len(target), block_size):
            self.checkpoint()
            t = target[start : start + block_size]
            if self.sparse:
                left = np.searchsorted(source, t - self.radius * sd, side="left")
                right = np.searchsorted(source, t + self.radius * sd, side="right")
            else:
                left, right = np.zeros(len(t), int), np.full(len(t), len(source))
            width = int(np.max(right - left))
            self.pairs += int(np.sum(right - left))
            self.dense_pairs += len(t) * len(source)
            if width == 0:
                result[start : start + len(t)] = -np.inf
                continue
            indices = left[:, None] + np.arange(width)
            valid = indices < right[:, None]
            indices = np.minimum(indices, len(source) - 1)
            z = (source[indices] - t[:, None]) / sd
            with np.errstate(over="ignore"):
                integrand = constant - 0.5 * z * z + values[indices]
            result[start : start + len(t)] = logsumexp(
                np.where(valid, integrand, -np.inf),
                axis=1,
            )
        return result

    def up(self, parent, child, duration, values, block_size):
        """Integrate child coordinates conditional on each parent coordinate."""
        return self._integrate(parent, child, duration, values, block_size)

    def down(self, parent, child, duration, values, block_size):
        """Integrate parent coordinates using the same forward Brownian density."""
        return self._integrate(child, parent, duration, values, block_size)

    def diagnostics(self, log_likelihood, log_coordinate_tail):
        """Bound prior mass omitted by both coordinate and increment truncation."""
        log_kernel_tail = (
            float(np.log(2 * self.internal_edges) + log_ndtr(-self.radius))
            if self.internal_edges and self.sparse
            else -np.inf
        )
        log_tail = float(np.logaddexp(log_coordinate_tail, log_kernel_tail))
        return dict(
            version=VERSION,
            panel_width=self.panel_width,
            kernel_tail_sd=self.radius,
            log_kernel_tail_bound=log_kernel_tail,
            log_combined_tail_bound=log_tail,
            log_relative_tail_proxy=log_tail - log_likelihood,
            estimated_array_mb=self.estimated_bytes / 2**20,
        )


def _compact(result):
    """Keep comparison summaries without retaining another set of density grids."""
    return replace(result, grids={}, weights={}, log_densities={})


def _changes(a, b, scales, tolerances):
    """Compare evidence, all categories and scaled first/second moments."""
    if a is None or b is None:
        return dict(
            passed=False,
            loglik_change=np.nan,
            probability_change=np.nan,
            moment_change=np.nan,
        )
    differences = dict(
        loglik_change=abs(a.log_likelihood - b.log_likelihood),
        probability_change=float(
            np.max(
                np.abs(
                    np.asarray(a.ancestral.probabilities.tolist())
                    - b.ancestral.probabilities.tolist()
                )
            )
        ),
        moment_change=float(
            np.max(
                np.abs(
                    a.ancestral[["mean", "sd"]].to_numpy()
                    - b.ancestral[["mean", "sd"]].to_numpy()
                )
                / scales[:, None]
            )
        ),
    )
    differences["passed"] = all(
        v <= t for v, t in zip(differences.values(), tolerances)
    )
    return differences


def _tail_target(log_likelihood, events, tail, tolerance):
    """Suggest a wider domain from evidence, without treating it as an error bound."""
    if not events:
        return tail + 2.0
    # The inverse log-CDF stays finite when ordinary evidence underflows.
    # Very loose requested tolerances need no Gaussian quantile above one half.
    log_probability = min(
        -np.log(2.0), np.log(tolerance) + log_likelihood - np.log(2 * events)
    )
    return max(tail + 2.0, float(-ndtri_exp(log_probability)) + 0.5)


def adaptive_prune_threshold(
    model,
    *,
    initial_order=6,
    max_order=32,
    initial_tail_sd=8.0,
    max_tail_sd=64.0,
    panel_width=4.0,
    loglik_tolerance=1e-6,
    probability_tolerance=1e-6,
    moment_tolerance=1e-5,
    tail_tolerance=1e-6,
    max_evaluations=16,
    max_seconds=120.0,
    max_points=32768,
    max_memory_mb=1024.0,
    block_size=64,
):
    """Refine a private fixed-threshold calculation within explicit budgets.

    Parameters
    ----------
    model : ThresholdTreeModel
        Validated fixed-cut Brownian model. Root treatment, state order, labeled
        alignment, missing/internal observations, units and exact zero-edge
        contraction retain the shared model's contracts. Diffusion is one.
    initial_order, max_order : int
        Initial and maximum Gauss–Legendre points PER PANEL (defaults 6, 32).
        Success requires agreement of two successive orders in each of two
        independently resolved domains. Orders grow by about 1.5 times.
    initial_tail_sd, max_tail_sd : float
        Initial and maximum prior-domain and Gaussian-band half widths, in
        their respective standard deviations (defaults 8, 64). Domains expand
        independently of resolution, informed by observation probability and
        the combined prior-tail union bound. If resolution reaches max_order
        while the tail diagnostic still fails, the current evidence guides a
        wider domain/band before an order-budget failure is declared. Fits that
        resolve before this limit retain their ordinary refinement path.
        This fallback grows by at most doubling (or adding two SDs for a tiny
        initial domain) and never exceeds max_tail_sd. It cannot establish
        convergence: two independently resolved domains are still required.
        Defaults are numerical controls,
        not model parameters. The root prior is not changed.
    panel_width : float
        Maximum panel length in local conditional Gaussian SDs; default four.
        Narrow branches and informative polytomies receive finer local grids.
    loglik_tolerance, probability_tolerance, moment_tolerance : float
        Positive absolute successive-grid tolerances (1e-6, 1e-6, 1e-5).
        Moment changes are divided by each node's prior marginal SD. A fixed
        root uses scale one. These are diagnostics, not certified error bounds.
    tail_tolerance : float
        Positive limit on combined omitted prior coordinate/increment mass
        divided by numerical evidence; default 1e-6. This proxy does not bound
        quadrature error or errors in unbounded liability moments.
    max_evaluations : int
        Maximum attempted evaluations, including failures; default 16.
    max_seconds : float
        Positive wall-clock budget; default 120 seconds. Checked cooperatively
        between nodes and matrix blocks. One NumPy operation or model validation
        can exceed the deadline; this is not an operating-system hard timeout.
    max_points : int
        Maximum points per internal group, default 32768. Checked before grids
        are allocated. Increasing this can substantially increase memory/work.
    max_memory_mb : float
        Array-work reservation in MiB, default 1024, including retained results
        and temporary arrays. This is a conservative working-array estimate,
        not a process-RSS guarantee; Python, input-model and library overhead
        are excluded. Budget exhaustion never implies successful convergence.
    block_size : int
        Maximum target rows per transition block, default 64.

    Returns
    -------
    dict
        result (last completed ThresholdPruningResult, or None), evaluations
        (table of attempts with refinement actions, tail_ok and domain_resolved),
        stable (bool), status (converged, budget_exhausted
        or numerical_failure), reason, seconds, and domain_change. An exhausted
        call retains its last result and failed diagnostics, with stable=False.
        Returned densities and category tuples are conditional on fixed model
        inputs; no estimated-cutpoint uncertainty or public fit API is added.
    """
    started = time.perf_counter()
    if not isinstance(model, ThresholdTreeModel) or model.free_thresholds:
        raise ToytreeError("Adaptive pruning requires a fixed-threshold model.")
    integers = [
        validate_positive_int(v, name)
        for v, name in (
            (initial_order, "initial_order"),
            (max_order, "max_order"),
            (max_evaluations, "max_evaluations"),
            (max_points, "max_points"),
            (block_size, "block_size"),
        )
    ]
    initial_order, max_order, max_evaluations, max_points, block_size = integers
    if initial_order < 4 or max_order <= initial_order:
        raise ToytreeError("Use 4 <= initial_order < max_order.")
    controls = [
        validate_finite_float(v, name)
        for v, name in (
            (initial_tail_sd, "initial_tail_sd"),
            (max_tail_sd, "max_tail_sd"),
            (panel_width, "panel_width"),
            (loglik_tolerance, "loglik_tolerance"),
            (probability_tolerance, "probability_tolerance"),
            (moment_tolerance, "moment_tolerance"),
            (tail_tolerance, "tail_tolerance"),
            (max_seconds, "max_seconds"),
            (max_memory_mb, "max_memory_mb"),
        )
    ]
    if any(v <= 0 for v in controls):
        raise ToytreeError("Adaptive numerical controls must be positive.")
    (
        tail,
        max_tail_sd,
        panel_width,
        loglik_tolerance,
        probability_tolerance,
        moment_tolerance,
        tail_tolerance,
        max_seconds,
        max_memory_mb,
    ) = controls
    if max_tail_sd <= tail:
        raise ToytreeError("max_tail_sd must exceed initial_tail_sd.")
    deadline = started + max_seconds
    variance = _prior_variances(model)
    ancestors = sorted(
        set(range(model.tree.ntips, model.tree.nnodes)) | {model.tree.nnodes - 1}
    )
    scales = np.sqrt(variance[model.node_groups[ancestors]])
    scales = np.where(scales > 0, scales, 1.0)
    tolerances = (loglik_tolerance, probability_tolerance, moment_tolerance)
    records, last, resolved_domain = [], None, None
    previous, order = None, initial_order
    domain_change = _changes(None, None, scales, tolerances)
    status, reason = "budget_exhausted", "max_evaluations exhausted"
    for attempt in range(max_evaluations):
        if tail > max_tail_sd:
            reason = "max_tail_sd exhausted"
            break
        reserve = (
            sum(
                a.nbytes
                for mapping in (last.grids, last.weights, last.log_densities)
                for a in mapping.values()
            )
            if last is not None
            else 0
        )
        rule = _CompositeRule(
            panel_width=panel_width,
            radius=tail,
            deadline=deadline,
            max_memory_mb=max_memory_mb,
            reserve_bytes=reserve,
            block_size=block_size,
        )
        beginning = time.perf_counter()
        try:
            result = prune_threshold(
                model,
                order=order,
                tail_sd=tail,
                block_size=block_size,
                max_points=max_points,
                _quadrature=rule,
            )
            rule.checkpoint()
            result.diagnostics.update(
                kernel_pairs=rule.pairs, dense_kernel_pairs=rule.dense_pairs
            )
            error = None
        except ToytreeError as exc:
            result, error = None, str(exc)
            status = (
                "budget_exhausted"
                if isinstance(exc, QuadratureBudgetError)
                else "numerical_failure"
            )
        difference = _changes(previous, result, scales, tolerances)
        record = dict(
            attempt=attempt + 1,
            order=order,
            tail_sd=tail,
            error=error,
            seconds=time.perf_counter() - beginning,
            estimated_array_mb=rule.estimated_bytes / 2**20,
            log_likelihood=result.log_likelihood if result else np.nan,
            domain_resolved=False,
            tail_ok=False,
            refinement="evaluate",
        )
        record.update(result.diagnostics if result else {})
        record.update(difference)
        records.append(record)
        if result is None:
            if (
                "domain misses observed support" in error
                or "no finite evidence" in error
            ):
                # A narrow initial domain or band can remove all numerical
                # support for a rare, but possible, observation configuration.
                status, reason = "budget_exhausted", "max_evaluations exhausted"
                records[-1]["refinement"] = "expand_missing_support"
                tail, order, previous = tail * 2, initial_order, None
                continue
            reason = error
            break
        last = result
        tail_ok = result.diagnostics["log_relative_tail_proxy"] <= np.log(
            tail_tolerance
        )
        records[-1]["tail_ok"] = bool(tail_ok)
        events = (
            len(result.grids) - int(model.root_fixed is not None) + rule.internal_edges
        )
        next_tail = _tail_target(result.log_likelihood, events, tail, tail_tolerance)
        checks = (
            difference["passed"]
            and result.diagnostics["max_kernel_mass_error"] <= loglik_tolerance
            and result.diagnostics["max_normalization_residual"] <= 1e-10
            and not result.diagnostics["evidence_exceeds_one"]
        )
        if not checks and not tail_ok and order >= max_order:
            # A narrow Gaussian band cuts through the integrand. For unlikely
            # observations its omitted mass can dwarf the evidence, and merely
            # increasing quadrature order need not resolve that moving boundary.
            # Rescue this stalled domain rather than declaring order exhaustion.
            # Waiting for the order limit preserves inexpensive resolved narrow
            # domains on ordinary inputs. Limit the evidence-guided growth; it
            # is a numerical width hint, not an accepted accuracy estimate.
            records[-1]["refinement"] = "expand_tail_after_order_limit"
            proposed_tail = min(next_tail, max(2 * tail, tail + 2), max_tail_sd)
            if proposed_tail <= tail:
                status, reason = "budget_exhausted", "max_tail_sd exhausted"
                break
            tail, order, previous = proposed_tail, initial_order, None
            # Keep only genuinely resolved earlier domains for comparison;
            # this unresolved result must not become a convergence reference.
            continue
        if not checks:
            records[-1]["refinement"] = "increase_order"
            if order >= max_order:
                status, reason = "budget_exhausted", "max_order exhausted"
                break
            previous = _compact(result)
            order = min(max_order, max(order + 1, int(np.ceil(order * 1.5))))
            continue

        domain_change = _changes(resolved_domain, result, scales, tolerances)
        records[-1]["domain_resolved"] = True
        if domain_change["passed"] and tail_ok:
            records[-1]["refinement"] = "converged"
            status, reason = "converged", "resolution, domain and tail checks passed"
            break
        resolved_domain = _compact(result)
        # Domain agreement remains a separate gate after order convergence.
        # Even a passing tail proxy requires a second independently resolved
        # domain; the evidence-derived width is not itself proof of accuracy.
        records[-1]["refinement"] = "expand_resolved_domain"
        tail = next_tail
        previous, order = None, initial_order
    stable = status == "converged"
    if last is not None:
        last.diagnostics.update(
            stable=stable,
            adaptive_status=status,
            adaptive_reason=reason,
            domain_change=domain_change,
        )
    return dict(
        result=last,
        evaluations=pd.DataFrame(records),
        stable=stable,
        status=status,
        reason=reason,
        seconds=time.perf_counter() - started,
        domain_change=domain_change,
    )
