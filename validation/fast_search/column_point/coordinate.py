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
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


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
    columns = [np.asfortranarray(data[0][cat]) for cat in range(scales.shape[0])]
    bounds = np.sum(np.abs(data[0]), axis=2)
    return data, shifts, factors, columns, bounds


@njit(cache=True, fastmath=False, error_model="numpy")
def point(length, prepared):
    """Sum categories on a common scale, retaining fragile-value fallbacks.

    A suppressed category has a factor below the floating-point range. Requiring
    total probability >= 1e-64 bounds its lost relative mass far below roundoff.
    The optimizer separately bypasses this path for extreme rate eigenvalues,
    which also bounds lost first- and second-derivative contributions.
    """
    data, shifts, factors, columns, bounds = prepared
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
    projected = np.empty((k, 3, m))
    for cat in range(k):
        rate = rates[cat] * eigen
        projected[cat, 0] = columns[cat] @ decay[cat]
        projected[cat, 1] = columns[cat] @ (decay[cat] * rate)
        projected[cat, 2] = columns[cat] @ (decay[cat] * rate * rate)
    matrices = np.empty((0, 0, 4, 4))
    total = grad = hess = 0.0
    for site in range(m):
        if unknown[site]:
            continue
        probability = first = second = 0.0
        for cat in range(k):
            p = projected[cat, 0, site]
            a = projected[cat, 1, site]
            b = projected[cat, 2, site]
            absolute = bounds[cat, site]
            if p <= 1e-8 * absolute:
                if matrices.shape[0] == 0:
                    matrices, status = checked_transitions(
                        np.array([length]), rates, eigen, vectors, pi
                    )
                    if status:
                        return np.inf, np.nan, np.nan
                mat = matrices[0, cat]
                d1 = rates[cat] * (q @ mat)
                d2 = rates[cat] * rates[cat] * (q2 @ mat)
                p = a = b = 0.0
                for i in range(4):
                    for j in range(4):
                        factor = left[cat, site, i] * right[cat, site, j] * pi[i]
                        p += factor * mat[i, j]
                        a += factor * d1[i, j]
                        b += factor * d2[i, j]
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
def optimize_scored(start, upper, data):
    """Use the unchanged scalar optimizer, with reusable mixture scale factors."""
    if (
        np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100
    ):
        return reference_optimize(start, upper, data)
    return _optimize_with_point(start, upper, prepare(data), point)
