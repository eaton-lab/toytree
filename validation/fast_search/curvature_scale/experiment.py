"""Validation-only observed-curvature scaling with unchanged solver tolerances."""

from unittest.mock import patch

import numpy as np
from scipy.optimize import minimize

from toytree.infer.src.likelihood import _sequence_parameters as parameters
from toytree.infer.src.likelihood import sequence_tree

original_joint = sequence_tree.joint_fit
original_minimize = parameters._joint_minimize


def curvature_minimize(fun, x0, *, ngroups, jac, method, bounds, options,
                       probe_factory):
    if method != "L-BFGS-B" or probe_factory is None:
        return original_minimize(fun, x0, ngroups=ngroups, jac=jac,
                                 method=method, bounds=bounds, options=options)
    base = np.ones(len(x0))
    base[:ngroups] = np.sqrt(np.maximum(x0[:ngroups], 1e-4))
    scale = base.copy()
    value, _ = fun(x0)
    probe = probe_factory(x0)
    for i, x in enumerate(x0):
        h = min(max(1e-4, abs(x) * .01), (x - bounds[i][0]) / 2,
                (bounds[i][1] - x) / 2)
        if not h > 0:
            continue
        if i < ngroups:
            plus, minus = probe(i, x + h), probe(i, x - h)
        else:
            a, b = x0.copy(), x0.copy()
            a[i] += h
            b[i] -= h
            plus, minus = fun(a, False), fun(b, False)
        curvature = (plus - 2 * value + minus) / (h * h)
        if np.isfinite(curvature) and curvature > 0:
            scale[i] = np.clip(1 / np.sqrt(curvature), .1 * base[i], 10 * base[i])

    def transformed(values):
        score, gradient = fun(values * scale)
        return score, gradient * scale

    options = dict(options)
    options["gtol"] *= min(1.0, float(scale.min()))
    fit = minimize(transformed, x0 / scale, jac=jac, method=method,
                   bounds=[(lo / s, hi / s) for (lo, hi), s in zip(bounds, scale)],
                   options=options)
    fit.x *= scale
    fit.jac /= scale
    fit.pop("hess_inv", None)
    return fit


def joint_fit(*args, **kwargs):
    def run(*a, **k):
        return curvature_minimize(*a, **k, probe_factory=kwargs.get("probe_factory"))

    with patch.object(parameters, "_joint_minimize", run):
        return original_joint(*args, **kwargs)
