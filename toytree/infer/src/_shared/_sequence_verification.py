"""Independent, bounded finite differences for joint likelihood verification."""

import numpy as np


def adaptive_derivative(objective, values, index, bounds, tolerance, base_value):
    """Refine a feasible second-order stencil without consulting analytic scores.

    Require two consecutive stable refinements and a roundoff estimate below
    one tenth of the existing derivative tolerance. At most nine estimates are
    tried. An unresolved estimate is never evidence that an analytic score is
    correct. Objective values are mean negative log likelihoods.
    """
    x = float(values[index])
    lo, hi = bounds[index]
    initial = 5e-5 * max(1.0, abs(x))
    left, right = x - lo, hi - x
    if min(left, right) >= initial:
        stencil, step = "centered", initial
    elif right >= left:
        stencil, step = "forward", min(initial, right / 2)
    else:
        stencil, step = "backward", min(initial, left / 2)
    previous = None
    stable = evaluations = 0
    estimate = difference = roundoff = np.nan
    converged = False
    for refinement in range(9):
        h = step / 2**refinement
        if h <= 0 or not np.isfinite(h):
            break
        if stencil == "centered":
            positions = (x - h, x + h)
        else:
            sign = 1 if stencil == "forward" else -1
            positions = (x + sign * h, x + sign * 2 * h)
        if (
            positions[0] == x
            or positions[1] == positions[0]
            or min(positions) < lo
            or max(positions) > hi
        ):
            break
        observed = []
        for position in positions:
            trial = values.copy()
            trial[index] = position
            observed.append(float(objective(trial, False)))
            evaluations += 1
        if not np.isfinite(observed).all() or not np.isfinite(base_value):
            stable = 0
            previous = None
            continue
        a, b = observed
        if stencil == "centered":
            estimate = (b - a) / (2 * h)
            magnitude = abs(a) + abs(b)
        else:
            estimate = sign * (4 * (a - base_value) - (b - base_value)) / (2 * h)
            magnitude = 3 * abs(base_value) + 4 * abs(a) + abs(b)
        roundoff = np.finfo(float).eps * magnitude / (2 * h)
        difference = np.nan if previous is None else abs(estimate - previous)
        if (
            previous is not None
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
    return dict(
        estimate=float(estimate),
        converged=converged,
        stencil=stencil,
        step=float(h),
        refinements=refinement,
        evaluations=evaluations,
        successive_difference=float(difference),
        roundoff_estimate=float(roundoff),
        convergence_tolerance=float(tolerance * 0.1),
    )
