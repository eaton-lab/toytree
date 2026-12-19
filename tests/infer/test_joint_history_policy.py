"""Larger fast-search history must preserve all fitting tolerances."""

import numpy as np
import pytest
from scipy.optimize import OptimizeResult

from toytree.infer.src.likelihood import _sequence_parameters as parameters
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration


@pytest.mark.parametrize("policy", ["all", "first_verified"])
@pytest.mark.parametrize("method", ["L-BFGS-B", "SLSQP"])
def test_history_is_scoped_without_changing_tolerances(monkeypatch, policy, method):
    """Fast history is an optimizer choice, not relaxed fit verification."""
    calls = []

    def solve(fun, x0, **kwargs):
        calls.append(kwargs)
        value, gradient = fun(x0)
        return OptimizeResult(x=x0.copy(), jac=gradient, fun=value, success=True)

    monkeypatch.setattr(parameters, "minimize", solve)
    starts = np.array([0.25, 1.0])
    options = dict(gtol=1e-7, ftol=1e-14, maxiter=100, maxls=50)
    original = options.copy()
    with search_configuration(SearchConfig(joint_starts=policy)):
        result = parameters._joint_minimize(
            lambda x: (float(x @ x), 2 * x),
            starts,
            ngroups=1,
            jac=True,
            method=method,
            bounds=[(0, 10), (0, 10)],
            options=options,
        )
    seen = calls[0]["options"]
    assert seen.get("maxcor") == (
        30 if policy == "first_verified" and method == "L-BFGS-B" else None
    )
    assert seen["ftol"] == original["ftol"]
    assert seen["gtol"] == original["gtol"] * (0.5 if method == "L-BFGS-B" else 1)
    assert seen["maxiter"] == original["maxiter"]
    assert seen["maxls"] == original["maxls"]
    assert options == original
    np.testing.assert_array_equal(result.x, starts)
    np.testing.assert_array_equal(result.jac, 2 * starts)
