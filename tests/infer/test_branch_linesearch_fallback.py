"""Finite abnormal line searches may retry, but never bypass verification."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood import sequence_tree as module


@pytest.fixture(autouse=True)
def scipy_optimizer(monkeypatch):
    """Exercise SciPy optimizer retry stages explicitly."""
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "scipy")


@pytest.fixture
def problem():
    """Simulate a small alignment for deterministic fallback tests."""
    tree = toytree.tree("((a:.12,b:.2):.05,c:.15,d:.1);")
    alignment = tree.pcm.simulate_sequence_alignment(
        500, seed=12, return_type="alignment"
    )
    return tree, alignment


def test_abnormal_retry_passes_all_checks(problem, monkeypatch):
    """Retry a finite abnormal stop and independently verify its returned fit."""
    original = module.minimize
    calls = []

    def minimize(*args, **kwargs):
        fit = original(*args, **kwargs)
        calls.append(kwargs["method"])
        if len(calls) == 1:
            fit.success = False
            fit.message = "ABNORMAL_TERMINATION_IN_LNSRCH"
        return fit

    monkeypatch.setattr(module, "minimize", minimize)
    tree, alignment = problem
    before = tree.write()
    fit = module.fit_sequence_tree(tree, alignment, full=True)
    assert calls[:2] == ["L-BFGS-B", "SLSQP"]
    assert fit["solver"]["success"]
    assert fit["solver"]["projected_gradient"] <= fit["solver"]["optimality_tolerance"]
    np.testing.assert_allclose(
        fit["log_likelihood"],
        toytree.infer.sequence_tree_loglikelihood(fit["tree"], alignment),
        atol=1e-9,
    )
    assert tree.write() == before


@pytest.mark.parametrize(
    "message,expected_calls",
    [("ABNORMAL_TERMINATION_IN_LNSRCH", 2), ("ITERATION LIMIT", 1)],
)
def test_failed_retry_is_not_accepted(problem, monkeypatch, message, expected_calls):
    """Retain error status when all eligible solver attempts fail."""
    original = module.minimize
    calls = []

    def minimize(*args, **kwargs):
        fit = original(*args, **kwargs)
        fit.success = False
        fit.message = message
        calls.append(1)
        return fit

    monkeypatch.setattr(module, "minimize", minimize)
    with pytest.raises(toytree.utils.ToytreeError, match="did not converge"):
        module.fit_sequence_tree(*problem)
    assert len(calls) == expected_calls
