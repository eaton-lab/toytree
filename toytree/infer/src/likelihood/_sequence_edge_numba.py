"""Compiled positive-state scalar probes for cached edge verification."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def objective(
    length,
    left,
    right,
    scales,
    rates,
    weights,
    eigen,
    vectors,
    pi,
    counts,
    unknown,
    nsites,
):
    """Retain checked transitions and marginalized category likelihoods."""
    matrices, status = checked_transitions(
        np.array([length]), rates, eigen, vectors, pi
    )
    if status:
        return np.nan
    logs = np.empty(len(rates))
    total = 0.0
    for site in range(len(counts)):
        if unknown[site]:
            continue
        maximum = -np.inf
        for cat in range(len(rates)):
            probability = 0.0
            for i in range(4):
                value = 0.0
                for j in range(4):
                    value += right[cat][site, j] * matrices[0, cat, i, j]
                probability += left[cat][site, i] * value
            logs[cat] = scales[cat][site] + np.log(probability) + np.log(weights[cat])
            maximum = max(maximum, logs[cat])
        if not np.isfinite(maximum):
            return np.inf
        if len(rates) == 1:
            total += counts[site] * logs[0]
        else:
            denominator = 0.0
            for cat in range(len(rates)):
                denominator += np.exp(logs[cat] - maximum)
            total += counts[site] * (maximum + np.log(denominator))
    return -total / nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def prepare_mixture_scales(scales, weights):
    k, m = len(scales), len(scales[0])
    shifts, factors = np.empty(m), np.empty((k, m))
    logweights = np.log(weights)
    for site in range(m):
        maximum = -np.inf
        for cat in range(k):
            maximum = max(maximum, scales[cat][site] + logweights[cat])
        shifts[site] = maximum
        for cat in range(k):
            factors[cat, site] = np.exp(scales[cat][site] + logweights[cat] - maximum)
    return shifts, factors


@njit(cache=True, fastmath=False, error_model="numpy")
def prepared_objective(
    length,
    left,
    right,
    scales,
    rates,
    weights,
    eigen,
    vectors,
    pi,
    counts,
    unknown,
    nsites,
    shifts,
    factors,
):
    matrices, status = checked_transitions(
        np.array([length]), rates, eigen, vectors, pi
    )
    if status:
        return np.nan
    total = 0.0
    for site in range(len(counts)):
        if unknown[site]:
            continue
        probability = 0.0
        for cat in range(len(rates)):
            p = 0.0
            for i in range(4):
                value = 0.0
                for j in range(4):
                    value += right[cat][site, j] * matrices[0, cat, i, j]
                p += left[cat][site, i] * value
            probability += factors[cat, site] * p
        # Positive normalized factors bound suppressed category mass. Keep the
        # original log-space calculation when common scaling cannot represent it.
        if not np.isfinite(probability) or probability < 1e-64:
            return objective(
                length,
                left,
                right,
                scales,
                rates,
                weights,
                eigen,
                vectors,
                pi,
                counts,
                unknown,
                nsites,
            )
        total += counts[site] * (shifts[site] + np.log(probability))
    return -total / nsites
