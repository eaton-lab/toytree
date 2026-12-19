"""Bounded local refinement with retained unchanged pendant contributions."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import optimize_scored
from toytree.infer.src.search._sequence_nni_numba import normalize
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def transform(side, matrix, output):
    """Refresh one pendant contribution after its branch length changes."""
    minima = np.ones(side.shape[0])
    for cat in range(side.shape[0]):
        for site in range(side.shape[1]):
            for i in range(4):
                output[cat, site, i] = 0.0
                for j in range(4):
                    output[cat, site, i] += side[cat, site, j] * matrix[cat, i, j]
                value = output[cat, site, i]
                if value > 0:
                    minima[cat] = min(minima[cat], value)
                source = side[cat, site, i]
                if (not np.isfinite(source) or not np.isfinite(value)
                    or source < 0 or source > 1 or value < 0
                    or 0 < source < 1e-64):
                    minima[cat] = 0.0
    return minima


@njit(cache=True, fastmath=False, error_model="numpy")
def factors(
    sides,
    logs,
    order,
    matrices,
    contrib,
    target,
    sqrt_pi,
    vectors,
    left,
    right,
    scales,
    coeff,
    safe,
):
    """Prepare only the needed flanks and project them in the same pass."""
    a, b, c, d = order
    lvec, rvec, across = np.empty(4), np.empty(4), np.empty(4)
    for cat in range(logs.shape[0]):
        for site in range(logs.shape[1]):
            if target == 4:
                for i in range(4):
                    lvec[i] = contrib[a, cat, site, i] * contrib[b, cat, site, i]
                    rvec[i] = contrib[c, cat, site, i] * contrib[d, cat, site, i]
                ls, rs = (1.0, 1.0) if safe[cat] else (normalize(lvec), normalize(rvec))
                left[cat, site] = lvec
                right[cat, site] = rvec
                scales[cat, site] = (
                    logs[cat, site]
                    if safe[cat]
                    else logs[cat, site] + np.log(ls) + np.log(rs)
                )
            else:
                if target == a or target == b:
                    first, second = c, d
                    other = b if target == a else a
                else:
                    first, second = a, b
                    other = d if target == c else c
                for i in range(4):
                    rvec[i] = (
                        contrib[first, cat, site, i] * contrib[second, cat, site, i]
                    )
                extra = 1.0 if safe[cat] else normalize(rvec)
                for i in range(4):
                    across[i] = 0.0
                    for j in range(4):
                        across[i] += matrices[4, cat, i, j] * rvec[j]
                    across[i] *= contrib[other, cat, site, i]
                norm = 1.0 if safe[cat] else normalize(across)
                left[cat, site] = sides[target][cat, site]
                right[cat, site] = across
                scales[cat, site] = (
                    logs[cat, site]
                    if safe[cat]
                    else logs[cat, site] + np.log(extra) + np.log(norm)
                )
            scales[cat, site] += 0.0
            for eigen in range(4):
                avalue = bvalue = 0.0
                for state in range(4):
                    avalue += (left[cat, site, state] * sqrt_pi[state]) * vectors[
                        state, eigen
                    ]
                    bvalue += (right[cat, site, state] * sqrt_pi[state]) * vectors[
                        state, eigen
                    ]
                coeff[cat, site, eigen] = avalue * bvalue


@njit(cache=True, fastmath=False, error_model="numpy")
def refine(sides, logs, order, start, upper, incumbent, constants):
    """Retain unchanged calculations without changing the five-sweep schedule.

    A contribution belongs to one pendant length; updating that length refreshes
    only its transition and contribution. Flank buffers are reused, and spectral
    projection follows preparation in the same pass. The central transition is updated
    when its length changes. All buffers are private to this invocation, so a
    rejected sweep or failed evaluation cannot alter the caller's cached state.
    Status zero reports finite local arithmetic, not certified optimality.
    """
    rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = constants
    x = start.copy()
    sqrt_pi = np.sqrt(pi)
    left, right = np.empty_like(sides[0]), np.empty_like(sides[0])
    coeff, scales = np.empty_like(sides[0]), np.empty_like(logs)
    contrib = np.empty((4, *sides[0].shape))
    matrices, status = checked_transitions(x, rates, eigen, vectors, pi)
    if status:
        return x, np.nan, 0, status, 0
    minima = np.empty((4, len(rates)))
    for edge in range(4):
        minima[edge] = transform(sides[edge], matrices[edge], contrib[edge])
    safe = np.empty(len(rates), dtype=np.bool_)
    eligible = (
        np.min(pi) >= 1e-16 and np.max(np.abs(rates[:, None] * eigen[None, :])) <= 1e32
    )
    evaluations, score = 0, np.nan
    for iteration in range(5):
        before = x.copy()
        initial, final = np.nan, np.nan
        for target in (4, 0, 1, 2, 3):
            for cat in range(len(rates)):
                safe[cat] = eligible
                for edge in range(4):
                    safe[cat] = safe[cat] and minima[edge, cat] >= 1e-16
                for i in range(4):
                    for j in range(4):
                        value = matrices[4, cat, i, j]
                        if not np.isfinite(value) or value < 0 or 0 < value < 1e-16:
                            safe[cat] = False
            factors(
                sides,
                logs,
                order,
                matrices,
                contrib,
                target,
                sqrt_pi,
                vectors,
                left,
                right,
                scales,
                coeff,
                safe,
            )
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
            x[target], calls, first, final = optimize_scored(x[target], upper, data)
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
                    minima[target] = transform(
                        sides[target], matrices[target], contrib[target]
                    )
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
