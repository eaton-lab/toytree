"""Common per-pattern mixture scales for repeated fixed-model edge probes."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    optimize_scored as reference_optimize,
)
from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    point as reference_point,
)


@njit(cache=True, fastmath=False, error_model="numpy", inline="always")
def _optimize_with_point(start, upper, data, point_function, counters):
    """Safeguarded scalar Newton proposals with monotone backtracking."""
    counters[0] += 1
    x = start
    value, gradient, curvature = point_function(x, data)
    initial = value
    evaluations = 1
    for iteration in range(40):
        if not np.isfinite(value):
            return start, evaluations, initial, value
        if (
            abs(gradient) < 1e-7
            or (x == 0 and gradient >= 0)
            or (x == upper and gradient <= 0)
        ):
            break
        candidate = x - gradient / curvature if curvature > 0 else np.nan
        if not np.isfinite(candidate) or candidate < 0 or candidate > upper:
            candidate = min(upper, 2 * x + 0.01) if gradient < 0 else 0.0
        accepted = False
        for backtrack in range(30):
            if candidate == x:
                break
            nv, ng, nh = point_function(candidate, data)
            evaluations += 1
            counters[1] += 1
            # Permit only a descent proposal with a smaller score when the
            # objective difference is indistinguishable at machine precision.
            # Independent full-tree acceptance tolerances remain unchanged.
            roundoff = 8 * np.finfo(np.float64).eps * max(1.0, abs(value))
            noise_floor = (
                nv <= value + roundoff
                and abs(ng) < abs(gradient)
                and gradient * (candidate - x) < 0
            )
            if np.isfinite(nv) and (nv <= value or noise_floor):
                counters[3] += 1
                if noise_floor and nv > value:
                    counters[4] += 1
                accepted = True
                break
            counters[2] += 1
            candidate = (candidate + x) * 0.5
        if not accepted:
            break
        previous = x
        x, value, gradient, curvature = candidate, nv, ng, nh
        if abs(x - previous) <= 1e-12 * max(1.0, abs(x)):
            break
    return x, evaluations, initial, value



@njit(cache=True, fastmath=False, error_model="numpy")
def prepare(data):
    """Fix category scale ratios for all branch trials on this coordinate."""
    scales, weights = data[1], data[5]
    shifts = np.empty(scales.shape[1])
    factors = np.empty_like(scales)
    for site in range(scales.shape[1]):
        maximum = -np.inf
        for cat in range(scales.shape[0]):
            maximum = max(maximum, scales[cat, site] + np.log(weights[cat]))
        shifts[site] = maximum
        for cat in range(scales.shape[0]):
            factors[cat, site] = np.exp(
                scales[cat, site] + np.log(weights[cat]) - maximum
            )
    return data, shifts, factors


@njit(cache=True, fastmath=False, error_model="numpy")
def point(length, prepared):
    """Sum categories on a common scale, retaining fragile-value fallbacks.

    A suppressed category has a factor below the floating-point range. Requiring
    total probability >= 1e-64 bounds its lost relative mass far below roundoff.
    The optimizer separately bypasses this path for extreme rate eigenvalues,
    which also bounds lost first- and second-derivative contributions.
    """
    data, shifts, factors = prepared
    (
        coeff,
        scales,
        left,
        right,
        rates,
        weights,
        eigen,
        vectors,
        pi,
        q,
        q2,
        counts,
        unknown,
        nsites,
    ) = data
    k, m, _ = coeff.shape
    decay = np.exp(length * rates[:, None] * eigen[None, :])
    total = grad = hess = 0.0
    for site in range(m):
        if unknown[site]:
            continue
        probability = first = second = 0.0
        for cat in range(k):
            p = a = b = absolute = 0.0
            for state in range(4):
                value = coeff[cat, site, state] * decay[cat, state]
                rate = rates[cat] * eigen[state]
                p += value
                a += value * rate
                b += value * rate * rate
                absolute += abs(value)
            if p <= 1e-8 * absolute:
                return reference_point(length, data)
            probability += factors[cat, site] * p
            first += factors[cat, site] * a
            second += factors[cat, site] * b
        # The common scale can suppress categories needed when the dominant
        # category has effectively zero probability. Retain the log-space path.
        if not np.isfinite(probability) or probability < 1e-64:
            return reference_point(length, data)
        g = first / probability
        h = second / probability - g * g
        if not np.isfinite(g) or not np.isfinite(h):
            return reference_point(length, data)
        total += counts[site] * (shifts[site] + np.log(probability))
        grad += counts[site] * g
        hess += counts[site] * h
    return -total / nsites, -grad / nsites, -hess / nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def constant_point(length, data):
    """Single rate, preserving site order and checked cancellation arithmetic."""
    (
        coeff,
        scales,
        left,
        right,
        rates,
        weights,
        eigen,
        vectors,
        pi,
        q,
        q2,
        counts,
        unknown,
        nsites,
    ) = data
    decay = np.exp(length * rates[:, None] * eigen[None, :])
    logweight = np.log(weights[0])
    total = grad = hess = 0.0
    for site in range(coeff.shape[1]):
        if unknown[site]:
            continue
        p = a = b = absolute = 0.0
        for state in range(4):
            value = coeff[0, site, state] * decay[0, state]
            rate = rates[0] * eigen[state]
            p += value
            a += value * rate
            b += value * rate * rate
            absolute += abs(value)
        if p <= 1e-8 * absolute:
            return reference_point(length, data)
        logp = scales[0, site] + np.log(p) + logweight
        if not np.isfinite(logp):
            return np.inf, np.nan, np.nan
        first = a / p if p > 0 else 0.0
        second = b / p if p > 0 else 0.0
        total += counts[site] * logp
        grad += counts[site] * first
        hess += counts[site] * (second - first * first)
    return -total / nsites, -grad / nsites, -hess / nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def optimize_scored(start, upper, data, counters):
    """Use the unchanged scalar optimizer, with reusable mixture scale factors."""
    if np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100:
        return reference_optimize(start, upper, data)
    if data[0].shape[0] == 1:
        return _optimize_with_point(start, upper, data, constant_point, counters)
    return _optimize_with_point(start, upper, prepare(data), point, counters)
