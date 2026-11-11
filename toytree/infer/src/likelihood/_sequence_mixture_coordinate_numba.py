"""Common per-pattern mixture scales for repeated fixed-model edge probes."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    _optimize_with_point,
)
from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    optimize_scored as reference_optimize,
)
from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    point as reference_point,
)
from toytree.infer.src.likelihood._sequence_site_vector_numba import (
    constant_point as vector_constant_point,
)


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
def optimize_scored(start, upper, data):
    """Use the unchanged scalar optimizer, with reusable mixture scale factors."""
    if np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100:
        return reference_optimize(start, upper, data)
    if data[0].shape[0] == 1:
        columns = np.ascontiguousarray(data[0][0].T)
        return _optimize_with_point(
            start, upper, (data, columns), vector_constant_point
        )
    return _optimize_with_point(start, upper, prepare(data), point)
