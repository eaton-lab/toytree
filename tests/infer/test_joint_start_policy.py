"""Start scheduling retains verification but can select a different local optimum."""

import numpy as np
import pytest
from scipy.optimize import OptimizeResult

from toytree.infer.src.likelihood import _sequence_parameters as module
from toytree.utils import ToytreeError


def fit(monkeypatch, corrupt=False):
    """Two local minima have unequal objective values and known derivatives."""

    def objective(x, jac=True):
        y = x[0] - 0.5
        value = y**2 * (y - 1) ** 2 + 0.1 * (1 - 3 * y**2 + 2 * y**3)
        gradient = 2 * y * (y - 1) * (2 * y - 1) + 0.1 * (-6 * y + 6 * y**2)
        if corrupt and x[0] < 1:
            gradient += 0.1
        return (value, np.array([gradient])) if jac else value

    def solve(fun, start, **kwargs):
        value, gradient = fun(start)
        return OptimizeResult(
            x=start.copy(),
            fun=value,
            jac=gradient,
            success=True,
            message="known local optimum",
            nit=1,
            nfev=1,
        )

    monkeypatch.setattr(module, "_joint_minimize", solve)
    return module.joint_fit(
        objective, [np.array([0.5]), np.array([1.5])], [(0, 2)], 1.0, 1, 20, 1e-6
    )[0]


@pytest.mark.parametrize(
    "policy,attempts,optimum", [("all", 2, 1.5), ("first_verified", 1, 0.5)]
)
def test_optimum_tradeoff(monkeypatch, policy, attempts, optimum):
    """Do not misrepresent first-verified as a best-of-all-starts policy."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", policy)
    result = fit(monkeypatch)
    assert result.x[0] == optimum
    assert len(result.attempts) == attempts
    assert result.verification["passed"]


def test_default_retains_all_starts(monkeypatch):
    """Keep the existing best-of-starts policy by default."""
    monkeypatch.delenv("TOYTREE_JOINT_STARTS", raising=False)
    result = fit(monkeypatch)
    assert len(result.attempts) == 2
    assert result.x[0] == 1.5


def test_rejected_first_continues(monkeypatch):
    """Even optimizer success must not bypass independent gradient rejection."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "first_verified")
    with pytest.warns(UserWarning, match="starts failed verification"):
        result = fit(monkeypatch, True)
    assert len(result.attempts) == 2
    assert not result.attempts[0]["accepted"]
    assert "derivative_disagreement" in result.attempts[0]["reasons"]
    assert result.x[0] == 1.5
    assert result.verification["passed"]


def test_invalid_policy(monkeypatch):
    """Reject misspelled policies before optimization."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "invalid")
    with pytest.raises(ToytreeError, match="TOYTREE_JOINT_STARTS"):
        fit(monkeypatch)
