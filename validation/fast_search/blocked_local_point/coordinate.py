"""Independent-site vectors with unchanged single-rate reductions."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import _optimize_with_point
from toytree.infer.src.likelihood._sequence_coordinate_numba import point as reference_point
from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import optimize_scored as original
from .vector import contributions


@njit(cache=True, fastmath=False, error_model="numpy")
def point(length, prepared):
    data, columns = prepared
    coeff, scales, left, right, rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = data
    decays = np.exp(length * rates[:, None] * eigen[None, :])
    decay = tuple((decays[0, 0], decays[0, 1], decays[0, 2], decays[0, 3]))
    r = tuple((rates[0] * eigen[0], rates[0] * eigen[1], rates[0] * eigen[2], rates[0] * eigen[3]))
    logweight = np.log(weights[0])
    total = grad = hess = 0.0
    n = coeff.shape[1]
    stop = n // 4 * 4
    for start in range(0, stop, 4):
        ps, firsts, seconds, absolutes = contributions(columns, start, decay, r)
        for lane in range(4):
            site = start + lane
            if unknown[site]:
                continue
            p, a, b, absolute = ps[lane], firsts[lane], seconds[lane], absolutes[lane]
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
    for site in range(stop, n):
        if unknown[site]:
            continue
        p = a = b = absolute = 0.0
        for state in range(4):
            value = coeff[0, site, state] * decays[0, state]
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
    if data[0].shape[0] != 1 or np.max(np.abs(data[4][:, None] * data[6][None, :])) > 1e100:
        return original(start, upper, data)
    columns = np.ascontiguousarray(data[0][0].T)
    return _optimize_with_point(start, upper, (data, columns), point)
