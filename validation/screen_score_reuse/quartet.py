import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import prepare_edge
from toytree.infer.src.search._sequence_quartet_numba import factors
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions
from validation.screen_score_reuse.coordinate import optimize_scored


@njit(cache=True, fastmath=False, error_model="numpy")
def sweep(sides, logs, order, start, upper, sweeps, constants):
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
