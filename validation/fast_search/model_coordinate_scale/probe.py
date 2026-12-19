"""Experimental fixed model-coordinate scaling; verification remains unscaled."""
import numpy as np
from scipy.optimize import minimize
from toytree.infer.src.likelihood._sequence_parameters import _joint_minimize as original


def factory(factor):
    def solve(fun, x0, *, ngroups, jac, method, bounds, options):
        if method != 'L-BFGS-B':
            return original(fun, x0, ngroups=ngroups, jac=jac, method=method, bounds=bounds, options=options)
        scale = np.ones(len(x0))
        scale[:ngroups] = np.sqrt(np.maximum(x0[:ngroups], 1e-4))
        scale[ngroups:] = factor

        def transformed(values):
            value, gradient = fun(values * scale)
            return value, gradient * scale

        options = dict(options, maxcor=30)
        options['gtol'] *= min(1.0, float(scale.min()))
        result = minimize(transformed, x0 / scale, jac=jac, method=method,
            bounds=[(lower / s, upper / s) for (lower, upper), s in zip(bounds, scale)],
            options=options)
        result.x *= scale
        result.jac /= scale
        result.pop('hess_inv', None)
        return result
    return solve
