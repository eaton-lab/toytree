"""Conditional category expectations and stable Gaussian interval masses."""

import numpy as np
from scipy.special import log_ndtr, logsumexp

from toytree.utils import ToytreeError


def log_normal_interval(lower, upper):
    """Log P(lower <= Z < upper) for a standard Normal, without mass clipping.

    Reflect positive intervals into the left tail before subtracting log CDFs.
    Very narrow finite intervals use four-point Gaussian quadrature: subtracting
    two nearly equal log CDFs would otherwise lose significant digits. Infinite
    endpoints are valid; an empty interval has exactly negative-infinite mass.
    """
    lower, upper = np.broadcast_arrays(
        np.asarray(lower, float), np.asarray(upper, float)
    )
    if np.isnan(lower).any() or np.isnan(upper).any():
        raise ToytreeError("Normal interval endpoints must not be NaN.")
    reflect = lower > 0
    a = np.where(reflect, -upper, lower)
    b = np.where(reflect, -lower, upper)
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        high, low = log_ndtr(b), log_ndtr(a)
        result = high + np.log(-np.expm1(low - high))
        width = b - a
        middle = a + width / 2
        narrow = (
            (width > 0) & np.isfinite(width) & (width * (1 + np.abs(middle)) < 1e-3)
        )
    if np.any(narrow):
        # Fixed quadrature nodes avoid an optional dependency or repeated setup.
        nodes = np.array(
            [
                -0.8611363115940526,
                -0.3399810435848563,
                0.3399810435848563,
                0.8611363115940526,
            ]
        )
        weights = np.array(
            [
                0.3478548451374539,
                0.6521451548625461,
                0.6521451548625461,
                0.3478548451374539,
            ]
        )
        z = middle[narrow, None] + width[narrow, None] * nodes / 2
        result = np.array(result, copy=True)
        result[narrow] = (
            np.log(width[narrow])
            - np.log(2)
            - 0.5 * np.log(2 * np.pi)
            + logsumexp(-0.5 * z * z + np.log(weights), axis=-1)
        )
    return np.where(lower < upper, result, -np.inf)


def validate_probability_method(method):
    """Validate the estimator even when no probability monitoring is requested."""
    if not isinstance(method, str) or method not in ("conditional", "indicator"):
        raise ToytreeError("probability_method must be 'conditional' or 'indicator'.")
    return method


def conditional_category_draws(model, fit, group):
    """Return chain/draw/category expectations for one contracted liability group.

    For an unobserved, free group its conditional liability is Gaussian given
    adjacent liabilities. Integrate that Gaussian over each draw's own cuts.
    Observations give exact one-hot probabilities. For a fixed root, integrate
    the first positive log gap conditional on other gaps and observed liabilities.
    A free OU optimum tied to the root is integrated jointly with that root.
    Columns are accumulated individually, bounding memory independently of tree
    size; tied optima and cut constraints can require nonadjacent columns.
    """
    from toytree.pcm.src.threshold._threshold_execution import read_draw_columns

    if getattr(model, "is_ou", False):
        return _ou_conditional_category_draws(model, fit, group)
    cuts = read_draw_columns(fit.threshold_draws)
    shape = (*cuts.shape[:2], model.nstates)
    fixed = np.zeros(model.nstates, dtype=bool)
    observed = model.observed[group]
    if observed >= 0:
        result = np.zeros(shape)
        result[..., observed] = 1.0
        return result, np.ones(model.nstates, dtype=bool)
    if group == model.root and model.root_fixed is not None:
        return _fixed_root_category_draws(model, fit, cuts)

    edges = np.flatnonzero(model.neighbor_row == group)
    adjacent = model.neighbor_column[edges]
    weights = model.neighbor_weight[edges] / model.total_weight[group]
    mean = np.full(
        cuts.shape[:2],
        model.prior_weight[group]
        * model.priors["root_mean"]
        / model.total_weight[group],
    )
    # Accumulate one neighbor at a time to bound memory even on large polytomies.
    for neighbor, weight in zip(adjacent, weights):
        column = read_draw_columns(fit.group_liability_draws, [neighbor])[..., 0]
        mean += weight * column
    bounds = np.concatenate(
        (
            np.full((*cuts.shape[:2], 1), -np.inf),
            cuts,
            np.full((*cuts.shape[:2], 1), np.inf),
        ),
        axis=-1,
    )
    z = (bounds - mean[..., None]) / model.conditional_sd[group]
    result = np.exp(log_normal_interval(z[..., :-1], z[..., 1:]))
    # Only mathematical constancy merits zero MCSE. Floating-point zeros or
    # ones in a varying conditional expectation are not evidence of certainty.
    constant_mean = all(
        g == model.root and model.root_fixed is not None for g in adjacent
    )
    if constant_mean:
        fixed[:] = not model.free_thresholds
        fixed[0] = True
    return result, fixed


def _ou_conditional_category_draws(model, fit, group):
    """Integrate each draw's OU conditional law with its own cuts and parameters.

    Ordinary nodes use adjacent liabilities; tied roots use all affected edges.
    Fixed roots use observed liabilities to constrain cuts. Arrays grow
    with draws and categories, never with draws times the squared node count.
    """
    from toytree.pcm.src.threshold._threshold_execution import read_draw_columns
    from toytree.pcm.src.threshold._threshold_ou_model import affine_ou

    cuts = read_draw_columns(fit.threshold_draws)
    shape = cuts.shape[:2]
    fixed = np.zeros(model.nstates, dtype=bool)
    if model.observed[group] >= 0:
        result = np.zeros((*shape, model.nstates))
        result[..., model.observed[group]] = 1
        return result, np.ones(model.nstates, dtype=bool)
    if group == model.root and model.root_fixed is not None:
        return _fixed_root_category_draws(model, fit, cuts)
    if group == model.root and model.root_tied:
        return _tied_root_category_draws(model, fit, cuts)

    process = read_draw_columns(fit.process_draws)
    alpha = process[..., 0]
    edges = np.flatnonzero((model.edge_parent == group) | (model.edge_child == group))
    scale = np.full(
        shape, model.priors["root_sd"] ** 2 if group == model.root else np.inf
    )
    for edge in edges:
        _, _, variance = affine_ou(alpha, model.edge_time[edge])
        scale = np.minimum(scale, variance)
    total, linear = np.zeros(shape), np.zeros(shape)
    if group == model.root:
        total += scale / model.priors["root_sd"] ** 2
        linear += total * model.priors["root_mean"]
    constant = model.alpha_input is not None
    for edge in edges:
        a, d, variance = affine_ou(alpha, model.edge_time[edge])
        regime = model.edge_regime[edge]
        b = d * process[..., 1 + regime]
        parent_side = model.edge_parent[edge] == group
        neighbor = model.edge_child[edge] if parent_side else model.edge_parent[edge]
        value = read_draw_columns(fit.group_liability_draws, [neighbor])[..., 0]
        weight = scale / variance
        if parent_side:
            total += weight * a * a
            linear += weight * a * (value - b)
        else:
            total += weight
            linear += weight * (a * value + b)
        constant = constant and (
            neighbor == model.root and model.root_fixed is not None
        )
        constant = constant and not model.optimum_free[regime]
    mean, sd = linear / total, np.sqrt(scale) / np.sqrt(total)
    bounds = np.concatenate(
        (np.full((*shape, 1), -np.inf), cuts, np.full((*shape, 1), np.inf)), axis=-1
    )
    z = (bounds - mean[..., None]) / sd[..., None]
    probabilities = np.exp(log_normal_interval(z[..., :-1], z[..., 1:]))
    if constant:
        fixed[:] = not model.free_thresholds
        fixed[0] = True
    # A terminal conditional centered exactly on the first cut has probability
    # one half below zero at every positive variance. Estimated alpha changes
    # its variance but cannot change this probability. Infer this from fixed
    # model inputs, never from numerically constant sampled values.
    if len(edges) == 1:
        edge = edges[0]
        centered_terminal = (
            model.edge_child[edge] == group
            and model.edge_parent[edge] == model.root
            and model.root_fixed == 0.0
            and model.optimum_input[model.edge_regime[edge]] == 0.0
        )
        if centered_terminal:
            fixed[0] = True
            if model.nstates == 2:
                fixed[:] = True
    return probabilities, fixed


def _fixed_root_category_draws(model, fit, cuts):
    """Integrate one log gap, retaining all other gaps and observed liabilities.

    The first positive gap translates every positive cut. Conditional on the
    other gaps and liabilities, its log has its Normal prior restricted to the
    intersection of all observed category constraints. This is a full Gibbs
    conditional, even with several gaps; it does not assume independent cuts.
    Averaging the resulting category probabilities estimates the same posterior
    quantity as indicator counting without changing the fitted draws.
    """
    from toytree.pcm.src.threshold._threshold_execution import read_draw_columns

    root = model.root_fixed
    fixed = np.zeros(model.nstates, dtype=bool)
    fixed[0] = True  # The first cut is fixed at zero under every supported model.
    if not model.free_thresholds or root <= 0:
        states = (root >= cuts).sum(axis=-1)
        return (states[..., None] == np.arange(model.nstates)).astype(float), np.ones(
            model.nstates, bool
        )

    # Remove just the first gap. Summing the remaining gaps avoids subtracting
    # two large cumulative cuts to recover a small residual offset.
    base = np.zeros_like(cuts[..., 1:])
    base[..., 1:] = np.cumsum(np.diff(cuts[..., 1:], axis=-1), axis=-1)
    lower = np.zeros(cuts.shape[:2])
    upper = np.full_like(lower, np.inf)
    for group in np.flatnonzero(model.observed >= 0):
        state = model.observed[group]
        value = read_draw_columns(fit.group_liability_draws, [group])[..., 0]
        # Cut j separates states <= j from states > j. Equality endpoints have
        # zero prior mass, so open/closed conventions do not affect integration.
        for j in range(1, model.nstates - 1):
            boundary = value - base[..., j - 1]
            if state <= j:
                lower = np.maximum(lower, boundary)
            else:
                upper = np.minimum(upper, boundary)
    if np.any(lower >= upper):
        raise ToytreeError(
            "Saved liabilities and cuts have no feasible conditional gap."
        )

    mean, sd = model.priors["log_gap_mean"][0], model.priors["log_gap_sd"][0]

    def standardized(bound):
        with np.errstate(divide="ignore"):
            return (np.log(np.maximum(bound, 0)) - mean) / sd

    denominator = log_normal_interval(standardized(lower), standardized(upper))
    probabilities = np.zeros((*cuts.shape[:2], model.nstates))
    for state in range(1, model.nstates):
        # For the root to occupy state s, its lower cut must be <= root and its
        # upper cut > root. Intersect that event with the feasible gap interval.
        lo = (
            lower
            if state == model.nstates - 1
            else np.maximum(lower, root - base[..., state - 1])
        )
        hi = upper if state == 1 else np.minimum(upper, root - base[..., state - 2])
        probabilities[..., state] = np.exp(
            log_normal_interval(standardized(lo), standardized(hi)) - denominator
        )
    # Without positive-state observations, the cuts retain their independent
    # priors. The first positive category depends only on the integrated first
    # gap, so its probability is known even when additional gaps are estimated.
    if np.all(model.observed <= 0):
        fixed[1] = True
        if model.nstates == 3:
            fixed[:] = True
    return probabilities, fixed


def _tied_root_category_draws(model, fit, cuts):
    """Integrate a free root-regime optimum and its identical root liability.

    Edges in that regime anywhere in the tree inform the shared optimum. Root
    edges in other regimes also inform it through their starting liability.
    Keep all other optima, nonroot liabilities, alpha and cuts at their paired
    posterior draw. Scaled precision accumulation avoids inverse tiny variances.
    """
    from toytree.pcm.src.threshold._threshold_execution import read_draw_columns
    from toytree.pcm.src.threshold._threshold_ou_model import affine_ou

    process = read_draw_columns(fit.process_draws)
    alpha = process[..., 0]
    regime = model.root_regime
    prior_sd = model.priors["optimum_sd"][regime]
    edges = np.flatnonzero(
        (model.edge_regime == regime) | (model.edge_parent == model.root)
    )
    scale = np.full(cuts.shape[:2], prior_sd**2)
    for edge in edges:
        _, _, variance = affine_ou(alpha, model.edge_time[edge])
        scale = np.minimum(scale, variance)
    precision = scale / prior_sd**2
    linear = precision * model.priors["optimum_mean"][regime]
    for edge in edges:
        a, d, variance = affine_ou(alpha, model.edge_time[edge])
        same = model.edge_regime[edge] == regime
        from_root = model.edge_parent[edge] == model.root
        coefficient = (d if same else 0) + (a if from_root else 0)
        target = read_draw_columns(fit.group_liability_draws, [model.edge_child[edge]])[
            ..., 0
        ].copy()
        if not from_root:
            parent = read_draw_columns(
                fit.group_liability_draws, [model.edge_parent[edge]]
            )[..., 0]
            target -= a * parent
        if not same:
            target -= d * process[..., 1 + model.edge_regime[edge]]
        weight = scale / variance
        precision += coefficient * coefficient * weight
        linear += coefficient * target * weight
    mean, sd = linear / precision, np.sqrt(scale) / np.sqrt(precision)
    bounds = np.concatenate(
        (
            np.full((*cuts.shape[:2], 1), -np.inf),
            cuts,
            np.full((*cuts.shape[:2], 1), np.inf),
        ),
        axis=-1,
    )
    z = (bounds - mean[..., None]) / sd[..., None]
    probabilities = np.exp(log_normal_interval(z[..., :-1], z[..., 1:]))
    fixed = np.full(model.nstates, False)
    if not len(edges):
        fixed[:] = not model.free_thresholds
        fixed[0] = True
    return probabilities, fixed
