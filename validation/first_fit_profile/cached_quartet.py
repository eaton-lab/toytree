"""Compiled scalar quartet sweeps for explicitly requested heuristic screening."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import optimize, prepare_edge
from toytree.infer.src.search._sequence_nni_numba import normalize
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def factors(sides, logs, order, matrices, contributions, target):
    """Construct two normalized flanks for one edge of a local quartet."""
    left = np.empty_like(sides[0])
    right = np.empty_like(left)
    scales = np.empty_like(logs)
    a, b, c, d = order
    lvec, rvec, across = np.empty(4), np.empty(4), np.empty(4)
    for cat in range(logs.shape[0]):
        for site in range(logs.shape[1]):
            contrib = contributions[:, cat, site]
            for i in range(4):
                lvec[i] = contrib[a, i] * contrib[b, i]
                rvec[i] = contrib[c, i] * contrib[d, i]
            ls, rs = normalize(lvec), normalize(rvec)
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
                norm = normalize(across)
                left[cat, site] = sides[target][cat, site]
                right[cat, site] = across
                scales[cat, site] = logs[cat, site] + np.log(extra) + np.log(norm)
    return left, right, scales


@njit(cache=True, fastmath=False, error_model="numpy")
def update_contribution(sides, matrices, contributions, edge):
    """Only the changed pendant edge affects its incoming contribution."""
    for cat in range(sides[edge].shape[0]):
        for site in range(sides[edge].shape[1]):
            for i in range(4):
                value = 0.0
                for j in range(4):
                    value += sides[edge][cat, site, j] * matrices[edge, cat, i, j]
                contributions[edge, cat, site, i] = value


@njit(cache=True, fastmath=False, error_model="numpy")
def sweep(sides, logs, order, start, upper, sweeps, constants):
    """Optimize sequential coordinates with positive-state cancellation fallback."""
    rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = constants
    x = start.copy()
    zeros = np.zeros_like(logs)
    sqrt_pi = np.sqrt(pi)
    evaluations = 0
    matrices, status = checked_transitions(x, rates, eigen, vectors, pi)
    if status:
        return x, evaluations, status
    contributions = np.empty((4, logs.shape[0], logs.shape[1], 4))
    for edge in range(4):
        update_contribution(sides, matrices, contributions, edge)
    for iteration in range(sweeps):
        before = x.copy()
        for target in (4, 0, 1, 2, 3):
            left, right, scales = factors(
                sides, logs, order, matrices, contributions, target
            )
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
            x[target], calls = optimize(x[target], upper, data)
            evaluations += calls
            changed, status = checked_transitions(
                np.array([x[target]]), rates, eigen, vectors, pi
            )
            if status:
                return x, evaluations, status
            matrices[target] = changed[0]
            if target != 4:
                update_contribution(sides, matrices, contributions, target)
        if np.max(np.abs(x - before)) < 1e-10:
            break
    return x, evaluations, 0
