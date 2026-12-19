"""Validation-only native point inside the unchanged scalar optimizer."""
import numpy as np
from numba import njit
from .adapter import point
from toytree.infer.src.likelihood._sequence_coordinate_numba import prepare_edge

@njit(cache=False, fastmath=False, error_model="numpy")
def optimize_scored(start, upper, data):
    """Safeguarded scalar Newton proposals with monotone backtracking."""
    x = start
    value, gradient, curvature = point(x, data)
    initial = value
    evaluations = 1
    for iteration in range(40):
        if not np.isfinite(value):
            return start, evaluations, initial, value
        if (
            abs(gradient) < 1e-7
            or (x == 0 and gradient >= 0)
            or (x == upper and gradient <= 0)
        ):
            break
        candidate = x - gradient / curvature if curvature > 0 else np.nan
        if not np.isfinite(candidate) or candidate < 0 or candidate > upper:
            candidate = min(upper, 2 * x + 0.01) if gradient < 0 else 0.0
        accepted = False
        for backtrack in range(30):
            if candidate == x:
                break
            nv, ng, nh = point(candidate, data)
            evaluations += 1
            # Permit only a descent proposal with a smaller score when the
            # objective difference is indistinguishable at machine precision.
            # Independent full-tree acceptance tolerances remain unchanged.
            roundoff = 8 * np.finfo(np.float64).eps * max(1.0, abs(value))
            noise_floor = (
                nv <= value + roundoff
                and abs(ng) < abs(gradient)
                and gradient * (candidate - x) < 0
            )
            if np.isfinite(nv) and (nv <= value or noise_floor):
                accepted = True
                break
            candidate = (candidate + x) * 0.5
        if not accepted:
            break
        previous = x
        x, value, gradient, curvature = candidate, nv, ng, nh
        if abs(x - previous) <= 1e-12 * max(1.0, abs(x)):
            break
    return x, evaluations, initial, value


