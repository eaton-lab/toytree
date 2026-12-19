"""Experimental positive-state scalar probes without analytical derivatives."""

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
