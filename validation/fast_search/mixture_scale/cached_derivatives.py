"""Common per-pattern mixture scales for repeated fixed-model edge probes."""
import numpy as np
from numba import njit
from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    point as reference_point, optimize_scored as reference_optimize,
)
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def prepare(data):
    scales, weights = data[1], data[5]
    shifts = np.empty(scales.shape[1])
    factors = np.empty_like(scales)
    for site in range(scales.shape[1]):
        maximum = -np.inf
        for cat in range(scales.shape[0]):
            maximum = max(maximum, scales[cat, site] + np.log(weights[cat]))
        shifts[site] = maximum
        for cat in range(scales.shape[0]):
            factors[cat, site] = np.exp(scales[cat, site] + np.log(weights[cat]) - maximum)
    return data, shifts, factors


@njit(cache=True, fastmath=False, error_model="numpy")
def point(length, prepared):
    data, shifts, factors = prepared
    (coeff, scales, left, right, rates, weights, eigen, vectors,
     pi, q, q2, counts, unknown, nsites) = data
    k, m, _ = coeff.shape
    decay = np.exp(length * rates[:, None] * eigen[None, :])
    matrices = np.empty((0, 0, 4, 4))
    first_mats = np.empty((0, 4, 4))
    second_mats = np.empty((0, 4, 4))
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
                if matrices.shape[0] == 0:
                    matrices, status = checked_transitions(
                        np.array([length]), rates, eigen, vectors, pi)
                    if status:
                        return np.inf, np.nan, np.nan
                    first_mats = np.empty((k, 4, 4))
                    second_mats = np.empty((k, 4, 4))
                    for group in range(k):
                        first_mats[group] = rates[group] * (q @ matrices[0, group])
                        second_mats[group] = rates[group] * rates[group] * (q2 @ matrices[0, group])
                mat = matrices[0, cat]
                d1 = first_mats[cat]
                d2 = second_mats[cat]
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
    if data[0].shape[0] == 1 or np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100:
        return reference_optimize(start, upper, data)
    return _optimize_scored(start, upper, prepare(data))


@njit(cache=True, fastmath=False, error_model="numpy")
def _optimize_scored(start, upper, data):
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
