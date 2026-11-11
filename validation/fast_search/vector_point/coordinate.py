"""Prototype: vectorize independent patterns without reassociating reductions."""
import numpy as np
from numba import njit
from toytree.infer.src.likelihood._sequence_coordinate_numba import _optimize_with_point
from toytree.infer.src.likelihood._sequence_coordinate_numba import point as reference_point
from toytree.infer.src.likelihood._sequence_coordinate_numba import optimize_scored as reference_optimize
from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import prepare as common_prepare


@njit(cache=True, fastmath=False, error_model='numpy')
def prepare(data):
    k, m, _ = data[0].shape
    columns = np.ascontiguousarray(np.transpose(data[0], (0, 2, 1)))
    scratch = np.empty((4, k, m))
    if k == 1:
        shifts, factors = np.empty(0), np.empty((0, 0))
    else:
        _, shifts, factors = common_prepare(data)
    return data, columns, scratch, shifts, factors


@njit(cache=True, fastmath=False, error_model='numpy')
def point(length, prepared):
    data, columns, scratch, shifts, factors = prepared
    coeff, scales, left, right, rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = data
    k, m, _ = coeff.shape
    decay = np.exp(length * rates[:, None] * eigen[None, :])
    scratch[:] = 0.0
    # Every lane is an independent site. State contributions retain their
    # original order; no fast-math or reduction reassociation is requested.
    for cat in range(k):
        for state in range(4):
            rate = rates[cat] * eigen[state]
            for site in range(m):
                value = columns[cat, state, site] * decay[cat, state]
                scratch[0, cat, site] += value
                scratch[1, cat, site] += value * rate
                scratch[2, cat, site] += value * rate * rate
                scratch[3, cat, site] += abs(value)
    total = grad = hess = 0.0
    if k == 1:
        logweight = np.log(weights[0])
        for site in range(m):
            if unknown[site]:
                continue
            p = scratch[0, 0, site]
            if p <= 1e-8 * scratch[3, 0, site]:
                return reference_point(length, data)
            logp = scales[0, site] + np.log(p) + logweight
            if not np.isfinite(logp):
                return np.inf, np.nan, np.nan
            first = scratch[1, 0, site] / p if p > 0 else 0.0
            second = scratch[2, 0, site] / p if p > 0 else 0.0
            total += counts[site] * logp
            grad += counts[site] * first
            hess += counts[site] * (second - first * first)
    else:
        for site in range(m):
            if unknown[site]:
                continue
            probability = first = second = 0.0
            for cat in range(k):
                p = scratch[0, cat, site]
                if p <= 1e-8 * scratch[3, cat, site]:
                    return reference_point(length, data)
                probability += factors[cat, site] * p
                first += factors[cat, site] * scratch[1, cat, site]
                second += factors[cat, site] * scratch[2, cat, site]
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


@njit(cache=True, fastmath=False, error_model='numpy')
def optimize_scored(start, upper, data):
    if np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100:
        return reference_optimize(start, upper, data)
    return _optimize_with_point(start, upper, prepare(data), point)
