"""Prototype stopping in original coordinates, with unchanged gradient target."""

import numpy as np
from scipy.optimize import minimize


def joint_minimize(fun, x0, *, ngroups, jac, method, bounds, options):
    """Keep scaling while checking the requested gradient in original units."""
    if method != "L-BFGS-B":
        return minimize(fun, x0, jac=jac, method=method, bounds=bounds, options=options)
    scale = np.ones(len(x0))
    scale[:ngroups] = np.sqrt(np.maximum(x0[:ngroups], 1e-4))
    lower, upper = np.asarray(bounds).T
    target = options["gtol"]
    last = None
    stopped = False

    def transformed(values):
        nonlocal last
        value, gradient = fun(values * scale)
        last = (values.copy(), value, np.asarray(gradient).copy())
        return value, gradient * scale

    def callback(values):
        nonlocal stopped
        if last is None or not np.array_equal(values, last[0]):
            return
        if not np.isfinite(last[1]) or not np.isfinite(last[2]).all():
            return
        x = values * scale
        projected = last[2].copy()
        projected[(x <= lower + 1e-8) & (projected > 0)] = 0
        projected[(x >= upper - 1e-8) & (projected < 0)] = 0
        if np.max(np.abs(projected)) <= target:
            stopped = True
            raise StopIteration

    options = dict(options)
    options["gtol"] *= min(1.0, float(scale.min()))
    result = minimize(
        transformed,
        x0 / scale,
        jac=jac,
        method=method,
        bounds=[(lo / s, hi / s) for (lo, hi), s in zip(bounds, scale)],
        options=options,
        callback=callback,
    )
    if stopped and last is not None and np.array_equal(result.x, last[0]):
        result.success = True
        result.status = 0
        result.message = "Original-coordinate projected gradient target reached."
    result.x *= scale
    result.jac /= scale
    result.pop("hess_inv", None)
    return result
