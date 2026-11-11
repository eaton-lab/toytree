"""Bounded coordinate refinement for the experimental fast-search driver."""

import numpy as np
from numba import njit

from toytree.infer.src._sequence_quartet_numba import sweep_scored


@njit(cache=True, fastmath=False, error_model="numpy")
def refine(sides, logs, order, start, upper, incumbent, constants):
    """Return retained lengths/score/count/status/sweeps without certification.

    At most five complete coordinate sweeps. A decreasing or below-incumbent
    sweep retains the preceding state, matching the inspected phangorn schedule.
    Status zero certifies only finite local arithmetic, never local optimality.
    """
    current = start.copy()
    score = np.nan
    evaluations = 0
    for iteration in range(5):
        trial, calls, status, initial, proposed = sweep_scored(
            sides, logs, order, current, upper, 1, constants
        )
        evaluations += calls
        if iteration == 0:
            score = initial
        if status or not np.isfinite(initial) or not np.isfinite(proposed):
            return current, score, evaluations, 1, iteration + 1
        if not np.isfinite(trial).all() or (trial < 0).any() or (trial > upper).any():
            return current, score, evaluations, 1, iteration + 1
        if proposed < initial or proposed < incumbent:
            return current, score, evaluations, 0, iteration + 1
        current = trial
        score = proposed
        # Handle an all-uninformative or exactly-zero log likelihood explicitly.
        relative = (proposed - initial) / max(abs(proposed), np.finfo(np.float64).tiny)
        if relative <= 1e-8:
            break
    return current, score, evaluations, 0, iteration + 1
