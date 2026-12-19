"""Joint-fit preconditioning preserves units, bounds and fallback semantics."""

import numpy as np
from scipy.optimize import OptimizeResult

from toytree.infer.src.likelihood import _sequence_parameters as module


def test_units_and_gradient(monkeypatch):
    """Check both chain-rule directions and finite/infinite bound conversion."""
    start = np.array([0.0, 0.04, 2.0])
    target = np.array([0.002, 0.1, -1.0])
    scale = np.array([0.01, 0.2, 1.0])
    bounds = [(0.0, 10.0), (0.0, 10.0), (-np.inf, np.inf)]
    options = dict(gtol=1e-8, ftol=1e-14, maxiter=200)

    def objective(x):
        return float(x @ x), 2 * x

    def solve(fun, x0, **kwargs):
        np.testing.assert_array_equal(x0, start / scale)
        value, gradient = fun(target / scale)
        assert value == objective(target)[0]
        np.testing.assert_array_equal(gradient, 2 * target * scale)
        np.testing.assert_array_equal(
            kwargs["bounds"], np.asarray(bounds) / scale[:, None]
        )
        assert kwargs["options"]["gtol"] == options["gtol"] * 0.01
        return OptimizeResult(
            x=target / scale, jac=gradient, fun=value, success=True, hess_inv="unused"
        )

    monkeypatch.setattr(module, "minimize", solve)
    result = module._joint_minimize(
        objective,
        start,
        ngroups=2,
        jac=True,
        method="L-BFGS-B",
        bounds=bounds,
        options=options,
    )
    np.testing.assert_array_equal(result.x, target)
    # Multiplication followed by division can round once on conversion back.
    np.testing.assert_array_max_ulp(result.jac, 2 * target, maxulp=1)
    np.testing.assert_array_equal(start, [0.0, 0.04, 2.0])
    assert options["gtol"] == 1e-8
    assert "hess_inv" not in result


def test_general_fallback_unchanged(monkeypatch):
    """The fallback solver receives original parameters and options."""
    start = np.array([0.01, 2.0])
    bounds = [(0.0, 10.0), (-np.inf, np.inf)]
    options = dict(maxiter=200, ftol=1e-14)

    def objective(x):
        return float(x @ x), 2 * x

    expected = object()

    def solve(fun, x0, **kwargs):
        assert fun is objective and x0 is start
        assert kwargs["bounds"] is bounds and kwargs["options"] is options
        return expected

    monkeypatch.setattr(module, "minimize", solve)
    assert (
        module._joint_minimize(
            objective,
            start,
            ngroups=1,
            jac=True,
            method="SLSQP",
            bounds=bounds,
            options=options,
        )
        is expected
    )
