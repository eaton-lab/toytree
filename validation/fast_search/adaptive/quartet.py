"""Compiled scalar quartet sweeps for explicitly requested heuristic screening."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import optimize_scored, prepare_edge
from toytree.infer.src.search._sequence_nni_numba import normalize
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False)
def adaptive_normalize(values):
    """Avoid redundant normalization where products remain far from underflow."""
    maximum = max(max(values[0], values[1]), max(values[2], values[3]))
    if maximum >= 1e-32:
        return 1.0
    return normalize(values)


@njit(cache=True, fastmath=False, error_model="numpy")
def factors(sides, logs, order, matrices, target):
    """Construct two normalized flanks for one edge of a local quartet."""
    left = np.empty_like(sides[0])
    right = np.empty_like(left)
    scales = np.empty_like(logs)
    a, b, c, d = order
    contrib = np.empty((4, 4))
    lvec, rvec, across = np.empty(4), np.empty(4), np.empty(4)
    for cat in range(logs.shape[0]):
        for site in range(logs.shape[1]):
            for edge in range(4):
                for i in range(4):
                    contrib[edge, i] = 0.0
                    for j in range(4):
                        contrib[edge, i] += (
                            sides[edge][cat, site, j] * matrices[edge, cat, i, j]
                        )
            for i in range(4):
                lvec[i] = contrib[a, i] * contrib[b, i]
                rvec[i] = contrib[c, i] * contrib[d, i]
            ls, rs = adaptive_normalize(lvec), adaptive_normalize(rvec)
            if target == 4:
                left[cat, site] = lvec
                right[cat, site] = rvec
                scales[cat, site] = logs[cat, site] + np.log(ls) + np.log(rs)
            else:
                if target == a or target == b:
                    opposite, extra = rvec, rs
                    other = b if target == a else a
                else:
                    opposite, extra = lvec, ls
                    other = d if target == c else c
                for i in range(4):
                    across[i] = 0.0
                    for j in range(4):
                        across[i] += matrices[4, cat, i, j] * opposite[j]
                    across[i] *= contrib[other, i]
                norm = adaptive_normalize(across)
                left[cat, site] = sides[target][cat, site]
                right[cat, site] = across
                scales[cat, site] = logs[cat, site] + np.log(extra) + np.log(norm)
    return left, right, scales


@njit(cache=True, fastmath=False, error_model="numpy")
def sweep_scored(sides, logs, order, start, upper, sweeps, constants):
    """Optimize sequential coordinates with positive-state cancellation fallback."""
    rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = constants
    x = start.copy()
    zeros = np.zeros_like(logs)
    sqrt_pi = np.sqrt(pi)
    evaluations = 0
    initial = final = np.nan
    for iteration in range(sweeps):
        before = x.copy()
        for target in (4, 0, 1, 2, 3):
            matrices, status = checked_transitions(x, rates, eigen, vectors, pi)
            if status:
                return x, evaluations, status, initial, final
            left, right, scales = factors(sides, logs, order, matrices, target)
            coeff, scales = prepare_edge(left, right, scales, zeros, sqrt_pi, vectors)
            data = (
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
            )
            x[target], calls, first, final = optimize_scored(x[target], upper, data)
            if iteration == 0 and target == 4:
                initial = first
            evaluations += calls
        if np.max(np.abs(x - before)) < 1e-10:
            break
    return x, evaluations, 0, -initial * nsites, -final * nsites


@njit(cache=True, fastmath=False, error_model="numpy")
def sweep(sides, logs, order, start, upper, sweeps, constants):
    """Retain the existing length/count/status interface for callers."""
    result = sweep_scored(sides, logs, order, start, upper, sweeps, constants)
    return result[0], result[1], result[2]
