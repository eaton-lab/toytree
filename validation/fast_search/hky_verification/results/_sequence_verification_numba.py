"""Bounded single-rate finite differences with unchanged stopping decisions."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_edge_numba import objective


@njit(cache=True, fastmath=False, error_model="numpy")
def derivative(x, lo, hi, tolerance, base_value, data):
    initial = 5e-5 * max(1.0, abs(x))
    left, right = x - lo, hi - x
    if min(left, right) >= initial:
        stencil, step = 0, initial
    elif right >= left:
        stencil, step = 1, min(initial, right / 2)
    else:
        stencil, step = -1, min(initial, left / 2)
    previous = np.nan
    has_previous = False
    stable = evaluations = 0
    estimate = difference = roundoff = np.nan
    converged = False
    invalid_transition = False
    for refinement in range(9):
        h = step / 2**refinement
        if h <= 0 or not np.isfinite(h):
            break
        if stencil == 0:
            first, second = x - h, x + h
        else:
            first, second = x + stencil * h, x + stencil * 2 * h
        if (
            first == x
            or second == first
            or min(first, second) < lo
            or max(first, second) > hi
        ):
            break
        a = objective(first, *data)
        b = objective(second, *data)
        evaluations += 2
        if np.isnan(a) or np.isnan(b):
            invalid_transition = True
            break
        if not np.isfinite(a) or not np.isfinite(b) or not np.isfinite(base_value):
            stable = 0
            has_previous = False
            continue
        if stencil == 0:
            estimate = (b - a) / (2 * h)
            magnitude = abs(a) + abs(b)
        else:
            estimate = stencil * (4 * (a - base_value) - (b - base_value)) / (2 * h)
            magnitude = 3 * abs(base_value) + 4 * abs(a) + abs(b)
        roundoff = np.finfo(np.float64).eps * magnitude / (2 * h)
        difference = abs(estimate - previous) if has_previous else np.nan
        if (
            has_previous
            and difference <= tolerance * 0.1
            and roundoff <= tolerance * 0.1
        ):
            stable += 1
        else:
            stable = 0
        if stable >= 2:
            converged = True
            break
        previous = estimate
        has_previous = True
    return (
        estimate,
        converged,
        stencil,
        h,
        refinement,
        evaluations,
        difference,
        roundoff,
        invalid_transition,
    )
