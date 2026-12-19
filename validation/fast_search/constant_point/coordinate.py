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
    if coeff.shape[0] == 1:
        return constant_point(length, data)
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
                b += value * rate * rate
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
                d2 = rates[cat] * rates[cat] * (q2 @ mat)
                p = a = b = 0.0
                for i in range(4):
                    for j in range(4):
                        factor = left[cat, site, i] * right[cat, site, j] * pi[i]
                        p += factor * mat[i, j]
                        a += factor * d1[i, j]
                        b += factor * d2[i, j]
            catlogs[cat] = scales[cat, site] + np.log(p) + np.log(weights[cat])
            first[cat] = a / p if p > 0 else 0.0
            second[cat] = b / p if p > 0 else 0.0
            maximum = max(maximum, catlogs[cat])
        if not np.isfinite(maximum):
            return np.inf, np.nan, np.nan
        if k == 1:
            total += counts[site] * catlogs[0]
            grad += counts[site] * first[0]
            hess += counts[site] * (second[0] - first[0] * first[0])
            continue
        denom = g = h = 0.0
        for cat in range(k):
            responsibility = np.exp(catlogs[cat] - maximum)
            denom += responsibility
            g += responsibility * first[cat]
            h += responsibility * second[cat]
        g /= denom
        total += counts[site] * (maximum + np.log(denom))
        grad += counts[site] * g
        hess += counts[site] * (h / denom - g * g)
    return -total / nsites, -grad / nsites, -hess / nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def optimize_scored(start, upper, data):
    """Safeguarded scalar Newton proposals with monotone backtracking."""
    x = start
    value, gradient, curvature = point(x, data)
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
            nv, ng, nh = point(candidate, data)
            evaluations += 1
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
                accepted = True
                break
            candidate = (candidate + x) * 0.5
        if not accepted:
            break
        previous = x
        x, value, gradient, curvature = candidate, nv, ng, nh
        if abs(x - previous) <= 1e-12 * max(1.0, abs(x)):
            break
    return x, evaluations, initial, value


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


@njit(cache=True, fastmath=False, error_model="numpy")
def constant_point(length, data):
    """Single rate, preserving site order and checked cancellation arithmetic."""
    (coeff, scales, left, right, rates, weights, eigen, vectors,
     pi, q, q2, counts, unknown, nsites) = data
    decay = np.exp(length * rates[:, None] * eigen[None, :])
    matrices = np.empty((0, 0, 4, 4))
    d1 = np.empty((4, 4))
    d2 = np.empty((4, 4))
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
            if matrices.shape[0] == 0:
                matrices, status = checked_transitions(
                    np.array([length]), rates, eigen, vectors, pi)
                if status:
                    return np.inf, np.nan, np.nan
                d1 = rates[0] * (q @ matrices[0, 0])
                d2 = rates[0] * rates[0] * (q2 @ matrices[0, 0])
            mat = matrices[0, 0]
            p = a = b = 0.0
            for i in range(4):
                for j in range(4):
                    factor = left[0, site, i] * right[0, site, j] * pi[i]
                    p += factor * mat[i, j]
                    a += factor * d1[i, j]
                    b += factor * d2[i, j]
        logp = scales[0, site] + np.log(p) + logweight
        if not np.isfinite(logp):
            return np.inf, np.nan, np.nan
        first = a / p if p > 0 else 0.0
        second = b / p if p > 0 else 0.0
        total += counts[site] * logp
        grad += counts[site] * first
        hess += counts[site] * (second - first * first)
    return -total / nsites, -grad / nsites, -hess / nsites
