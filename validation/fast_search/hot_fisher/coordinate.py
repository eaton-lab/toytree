"""Common per-pattern mixture scales for repeated fixed-model edge probes."""

import numpy as np
from numba import njit

from validation.fast_search.fisher.coordinate import optimize_scored as reference_optimize
from validation.fast_search.fisher.coordinate import point as reference_point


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
    """Return objective, gradient and outer-product curvature on a common scale.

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
                absolute += abs(value)
            if p <= 1e-8 * absolute:
                return reference_point(length, data)
            probability += factors[cat, site] * p
            first += factors[cat, site] * a
        # The common scale can suppress categories needed when the dominant
        # category has effectively zero probability. Retain the log-space path.
        if not np.isfinite(probability) or probability < 1e-64:
            return reference_point(length, data)
        g = first / probability
        h = -g * g
        if not np.isfinite(g) or not np.isfinite(h):
            return reference_point(length, data)
        total += counts[site] * (shifts[site] + np.log(probability))
        grad += counts[site] * g
        hess += counts[site] * h
    return -total / nsites, -grad / nsites, -hess / nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def constant_point(length, data):
    """Single-rate objective, gradient and outer-product curvature."""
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
            absolute += abs(value)
        if p <= 1e-8 * absolute:
            return reference_point(length, data)
        logp = scales[0, site] + np.log(p) + logweight
        if not np.isfinite(logp):
            return np.inf, np.nan, np.nan
        first = a / p if p > 0 else 0.0
        second = 0.0
        total += counts[site] * logp
        grad += counts[site] * first
        hess += counts[site] * (second - first * first)
    return -total / nsites, -grad / nsites, -hess / nsites


@njit(cache=True, fastmath=False, error_model="numpy", inline="always")
def optimize_with_point(start, upper, data, point_function, nsites):
    """Phangorn-style log-edge Fisher steps, retaining stable probabilities."""
    x = start
    value, gradient, curvature = point_function(x, data)
    initial = value
    calls = 1
    scale = 1.0
    delta = 0.0
    for iteration in range(10):
        if not np.isfinite(value):
            return start, calls, initial, value
        if (x == 0 and gradient >= 0) or (x == upper and gradient <= 0):
            break
        if curvature <= 0 or not np.isfinite(curvature):
            break
        if x == 0:
            candidate = min(upper, .01)
        else:
            if scale > .6:
                delta = min(3., -gradient / (x * curvature))
            candidate = min(upper, x * np.exp(scale * delta))
        nv, ng, nh = point_function(candidate, data)
        calls += 1
        if not np.isfinite(nv) or nv > value:
            scale *= .5
            continue
        improvement = (value - nv) * nsites
        x, value, gradient, curvature = candidate, nv, ng, nh
        scale = 1.0
        if improvement <= 1e-5:
            break
    return x, calls, initial, value


@njit(cache=True, fastmath=False, error_model="numpy")
def optimize_scored(start, upper, data):
    if np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100:
        return reference_optimize(start, upper, data)
    if data[0].shape[0] == 1:
        return optimize_with_point(start, upper, data, constant_point, data[-1])
    return optimize_with_point(start, upper, prepare(data), point, data[-1])
