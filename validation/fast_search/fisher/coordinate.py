"""Optional serial spectral coordinate optimization for fixed-model branch fits."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def point(length, data):
    """Stable mixture objective and two scalar derivatives at a fixed edge."""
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
    catlogs = np.empty(k)
    first, second = np.empty(k), np.empty(k)
    matrices = np.empty((0, 0, 4, 4))
    total = grad = hess = 0.0
    for site in range(m):
        if unknown[site]:
            continue
        maximum = -np.inf
        for cat in range(k):
            p = a = b = absolute = 0.0
            for state in range(4):
                value = coeff[cat, site, state] * decay[cat, state]
                rate = rates[cat] * eigen[state]
                p += value
                a += value * rate
                absolute += abs(value)
            # Near-zero cancellation requires the positive-state calculation.
            if p <= 1e-8 * absolute:
                if matrices.shape[0] == 0:
                    matrices, status = checked_transitions(
                        np.array([length]), rates, eigen, vectors, pi
                    )
                    if status:
                        return np.inf, np.nan, np.nan
                mat = matrices[0, cat]
                d1 = rates[cat] * (q @ mat)
                p = a = b = 0.0
                for i in range(4):
                    for j in range(4):
                        factor = left[cat, site, i] * right[cat, site, j] * pi[i]
                        p += factor * mat[i, j]
                        a += factor * d1[i, j]
            catlogs[cat] = scales[cat, site] + np.log(p) + np.log(weights[cat])
            first[cat] = a / p if p > 0 else 0.0
            second[cat] = b / p if p > 0 else 0.0
            maximum = max(maximum, catlogs[cat])
        if not np.isfinite(maximum):
            return np.inf, np.nan, np.nan
        if k == 1:
            total += counts[site] * catlogs[0]
            grad += counts[site] * first[0]
            hess -= counts[site] * first[0] * first[0]
            continue
        denom = g = h = 0.0
        for cat in range(k):
            responsibility = np.exp(catlogs[cat] - maximum)
            denom += responsibility
            g += responsibility * first[cat]
        g /= denom
        total += counts[site] * (maximum + np.log(denom))
        grad += counts[site] * g
        hess -= counts[site] * g * g
    return -total / nsites, -grad / nsites, -hess / nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def optimize_scored(start, upper, data):
    """Phangorn-style log-edge Fisher steps, retaining stable probabilities."""
    x = start
    value, gradient, curvature = point(x, data)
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
        nv, ng, nh = point(candidate, data)
        calls += 1
        if not np.isfinite(nv) or nv > value:
            scale *= .5
            continue
        improvement = (value - nv) * data[-1]
        x, value, gradient, curvature = candidate, nv, ng, nh
        scale = 1.0
        if improvement <= 1e-5:
            break
    return x, calls, initial, value


@njit(cache=True, fastmath=False, error_model="numpy")
def optimize(start, upper, data):
    """Keep the coordinate optimizer's existing length/count interface."""
    result = optimize_scored(start, upper, data)
    return result[0], result[1]


@njit(cache=True, fastmath=False, error_model="numpy")
def accumulate_message(values, logs, partial, scales, transitions):
    """Multiply a directional contribution and rescale without temporary arrays."""
    for cat in range(values.shape[0]):
        for site in range(values.shape[1]):
            maximum = 0.0
            for state in range(4):
                contribution = 0.0
                for other in range(4):
                    contribution += (
                        partial[cat, site, other] * transitions[cat, state, other]
                    )
                values[cat, site, state] *= contribution
                maximum = max(maximum, values[cat, site, state])
            divisor = maximum if maximum > 0 else 1.0
            for state in range(4):
                values[cat, site, state] /= divisor
            logs[cat, site] += scales[cat, site] + np.log(maximum)


@njit(cache=True, fastmath=False)
def prepare_edge(left, right, left_scale, right_scale, sqrt_pi, vectors):
    """Project both flanks with one allocation per returned array."""
    coeff = np.empty_like(left)
    scales = np.empty_like(left_scale)
    for cat in range(left.shape[0]):
        for site in range(left.shape[1]):
            scales[cat, site] = left_scale[cat, site] + right_scale[cat, site]
            for eigen in range(4):
                a = b = 0.0
                for state in range(4):
                    a += (left[cat, site, state] * sqrt_pi[state]) * vectors[
                        state, eigen
                    ]
                    b += (right[cat, site, state] * sqrt_pi[state]) * vectors[
                        state, eigen
                    ]
                coeff[cat, site, eigen] = a * b
    return coeff, scales
