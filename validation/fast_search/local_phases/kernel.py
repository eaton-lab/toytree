"""Bounded local refinement with retained unchanged pendant contributions."""

import numpy as np
from numba import njit
from .cycles import cycles

from toytree.infer.src.likelihood._sequence_coordinate_numba import prepare_edge
from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import optimize_scored
from toytree.infer.src.search._sequence_nni_numba import normalize
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def transform(side, matrix, output):
    """Refresh one pendant contribution after its branch length changes."""
    for cat in range(side.shape[0]):
        for site in range(side.shape[1]):
            for i in range(4):
                output[cat, site, i] = 0.0
                for j in range(4):
                    output[cat, site, i] += side[cat, site, j] * matrix[cat, i, j]


@njit(cache=True, fastmath=False, error_model="numpy")
def factors(sides, logs, order, matrices, contrib, target):
    """Construct stable flanks using the current four pendant contributions."""
    left = np.empty_like(sides[0])
    right = np.empty_like(left)
    scales = np.empty_like(logs)
    a, b, c, d = order
    lvec, rvec, across = np.empty(4), np.empty(4), np.empty(4)
    for cat in range(logs.shape[0]):
        for site in range(logs.shape[1]):
            for i in range(4):
                lvec[i] = contrib[a, cat, site, i] * contrib[b, cat, site, i]
                rvec[i] = contrib[c, cat, site, i] * contrib[d, cat, site, i]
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
                    across[i] *= contrib[other, cat, site, i]
                norm = normalize(across)
                left[cat, site] = sides[target][cat, site]
                right[cat, site] = across
                scales[cat, site] = logs[cat, site] + np.log(extra) + np.log(norm)
    return left, right, scales


@njit(cache=True, fastmath=False, error_model="numpy")
def refine(sides, logs, order, start, upper, incumbent, constants, timings):
    """Retain unchanged calculations without changing the five-sweep schedule.

    A contribution belongs to one pendant length; updating that length refreshes
    only its transition and contribution. The central transition is also updated
    when its length changes. All buffers are private to this invocation, so a
    rejected sweep or failed evaluation cannot alter the caller's cached state.
    Status zero reports finite local arithmetic, not certified optimality.
    """
    rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = constants
    x = start.copy()
    zeros, sqrt_pi = np.zeros_like(logs), np.sqrt(pi)
    contrib = np.empty((4, *sides[0].shape))
    matrices, status = checked_transitions(x, rates, eigen, vectors, pi)
    if status:
        return x, np.nan, 0, status, 0
    for edge in range(4):
        transform(sides[edge], matrices[edge], contrib[edge])
    evaluations, score = 0, np.nan
    for iteration in range(5):
        before = x.copy()
        initial, final = np.nan, np.nan
        for target in (4, 0, 1, 2, 3):
            tick = cycles()
            left, right, scales = factors(sides, logs, order, matrices, contrib, target)
            timings[0] += cycles() - tick
            tick = cycles()
            coeff, scales = prepare_edge(left, right, scales, zeros, sqrt_pi, vectors)
            timings[1] += cycles() - tick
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
            previous = x[target]
            tick = cycles()
            x[target], calls, first, final = optimize_scored(x[target], upper, data)
            timings[2] += cycles() - tick
            evaluations += calls
            if target == 4:
                initial = -first * nsites
                if iteration == 0:
                    score = initial
            if x[target] != previous:
                updated, status = checked_transitions(
                    x[target : target + 1], rates, eigen, vectors, pi
                )
                if status:
                    return before, score, evaluations, status, iteration + 1
                matrices[target] = updated[0]
                if target < 4:
                    transform(sides[target], matrices[target], contrib[target])
        proposed = -final * nsites
        if (
            not np.isfinite(initial)
            or not np.isfinite(proposed)
            or not np.isfinite(x).all()
            or (x < 0).any()
            or (x > upper).any()
        ):
            return before, score, evaluations, 1, iteration + 1
        if proposed < initial or proposed < incumbent:
            return before, score, evaluations, 0, iteration + 1
        score = proposed
        if (proposed - initial) / max(abs(proposed), np.finfo(np.float64).tiny) <= 1e-8:
            break
    return x, score, evaluations, 0, iteration + 1
