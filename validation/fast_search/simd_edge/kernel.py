"""Compiled positive-state scalar probes for cached edge verification."""

import numpy as np
from numba import njit
from validation.fast_search.simd_reverse.vector import dot4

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
            values = dot4((right[cat][site,0], right[cat][site,1], right[cat][site,2], right[cat][site,3]),
                          (matrices[0,cat,0,0],matrices[0,cat,1,0],matrices[0,cat,2,0],matrices[0,cat,3,0],matrices[0,cat,0,1],matrices[0,cat,1,1],matrices[0,cat,2,1],matrices[0,cat,3,1],matrices[0,cat,0,2],matrices[0,cat,1,2],matrices[0,cat,2,2],matrices[0,cat,3,2],matrices[0,cat,0,3],matrices[0,cat,1,3],matrices[0,cat,2,3],matrices[0,cat,3,3]))
            probability = 0.0 + left[cat][site,0] * values[0]
            probability += left[cat][site,1] * values[1]
            probability += left[cat][site,2] * values[2]
            probability += left[cat][site,3] * values[3]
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
