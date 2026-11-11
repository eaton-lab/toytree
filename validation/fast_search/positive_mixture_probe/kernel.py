"""Common category scales for independent positive-state verification probes."""
import numpy as np
from numba import njit
from toytree.infer.src.likelihood._sequence_edge_numba import objective as reference
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model='numpy')
def prepare(scales, weights):
    k, m = len(scales), len(scales[0])
    shifts, factors = np.empty(m), np.empty((k,m))
    logweights = np.log(weights)
    for site in range(m):
        maximum = -np.inf
        for cat in range(k):
            maximum = max(maximum, scales[cat][site] + logweights[cat])
        shifts[site] = maximum
        for cat in range(k):
            factors[cat,site] = np.exp(scales[cat][site] + logweights[cat] - maximum)
    return shifts, factors


@njit(cache=True, fastmath=False, error_model='numpy')
def objective(length, left, right, scales, rates, weights, eigen, vectors, pi,
              counts, unknown, nsites, shifts, factors):
    matrices, status = checked_transitions(np.array([length]), rates, eigen, vectors, pi)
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
                    value += right[cat][site,j] * matrices[0,cat,i,j]
                p += left[cat][site,i] * value
            probability += factors[cat,site] * p
        # Positive normalized factors bound suppressed category mass. Keep the
        # original log-space calculation when common scaling cannot represent it.
        if not np.isfinite(probability) or probability < 1e-64:
            return reference(length,left,right,scales,rates,weights,eigen,vectors,pi,
                             counts,unknown,nsites)
        total += counts[site] * (shifts[site] + np.log(probability))
    return -total / nsites
