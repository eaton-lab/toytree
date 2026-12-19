"""Regression and bounded-retry checks for branch-only fitting."""

from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood import sequence_tree as module
from toytree.utils import ToytreeError

BASE = Path(__file__).resolve().parents[2] / "validation/branch_fit_reliability"


@pytest.fixture(autouse=True)
def scipy_optimizer(monkeypatch):
    """Exercise SciPy optimizer retry stages explicitly."""
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "scipy")


def fixture():
    """Load the materialized 30-tip search start that stalled in SLSQP."""
    return (
        toytree.tree(BASE / "start.nwk"),
        toytree.io.read_alignment(BASE / "alignment.fasta"),
    )


@pytest.mark.parametrize("backend", ["numpy", "numba"])
def test_stalled_fallback_is_refined_and_independently_checked(monkeypatch, backend):
    """Recover the saved failure with full-pruning optimality and work checks."""
    if backend == "numba":
        pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", backend)
    stages = []
    real = module.minimize

    def record(*args, **kwargs):
        result = real(*args, **kwargs)
        stages.append(result)
        return result

    monkeypatch.setattr(module, "minimize", record)
    tree, alignment = fixture()
    before = tree.write(dist_formatter="%.17g")
    data = alignment.to_numpy()
    result = module.fit_sequence_tree(tree, alignment, full=True)
    fitted = result["tree"]
    # Stable transitions can reach stationarity in the first fallback. The
    # controlled test below independently exercises the bounded third stage.
    assert 2 <= len(stages) <= 3
    assert result["solver"]["iterations"] == sum(s.nit for s in stages)
    assert result["solver"]["evaluations"] == sum(s.nfev for s in stages)
    assert result["solver"]["projected_gradient"] <= 1e-5
    assert result["solver"]["optimality_tolerance"] == 1e-5
    assert fitted.get_topology_id() == tree.get_topology_id()
    assert [(n.idx, n.name) for n in fitted] == [(n.idx, n.name) for n in tree]
    assert before == tree.write(dist_formatter="%.17g")
    np.testing.assert_array_equal(data, alignment.to_numpy())
    score = toytree.infer.sequence_tree_loglikelihood(fitted, alignment)
    assert score == pytest.approx(result["log_likelihood"], abs=1e-8)
    # Full pruning at independently perturbed edges, without the fitter's cache.
    for node in fitted[:-1]:
        length = node.dist
        h = 1e-6
        node._dist = length + h
        above = toytree.infer.sequence_tree_loglikelihood(fitted, alignment)
        node._dist = max(0, length - h)
        below = toytree.infer.sequence_tree_loglikelihood(fitted, alignment)
        node._dist = length
        assert max(above, below) <= score + 3e-7
        if length > h:
            assert abs((above - below) / (2 * h * alignment.nsites)) <= 1e-5
        else:
            assert (above - score) / (h * alignment.nsites) <= 1e-5


@pytest.mark.parametrize("outcome", ["failure", "stalled"])
def test_refinement_is_once_bounded_and_cannot_bypass_checks(monkeypatch, outcome):
    """A failed or still nonstationary retry must raise, without another retry."""
    tree, alignment = fixture()
    calls = []
    stalled = None

    def controlled(fun, x, **kwargs):
        nonlocal stalled
        calls.append(kwargs)
        if len(calls) == 1:
            # Force the fallback using a successful but nonstationary real start.
            value, grad = fun(x)
            from scipy.optimize import OptimizeResult

            return OptimizeResult(
                x=x,
                fun=value,
                jac=grad,
                success=True,
                message="forced stall",
                nit=0,
                nfev=1,
            )
        if len(calls) == 2:
            value, grad = fun(x)
            from scipy.optimize import OptimizeResult

            stalled = OptimizeResult(
                x=x,
                fun=value,
                jac=grad,
                success=True,
                message="forced SLSQP stall",
                nit=0,
                nfev=1,
            )
            return stalled
        assert len(calls) == 3
        if outcome == "stalled":
            return stalled
        if outcome == "failure":
            stalled.success = False
            return stalled
        raise AssertionError("Unexpected outcome")

    monkeypatch.setattr(module, "minimize", controlled)
    with pytest.raises(ToytreeError, match="optimality|converge"):
        module.fit_sequence_tree(tree, alignment)
    assert [c["method"] for c in calls] == ["L-BFGS-B", "SLSQP", "L-BFGS-B"]
    assert all(c["options"]["maxiter"] == 500 for c in calls)


def test_ordinary_success_has_no_extra_optimizer_stage(monkeypatch):
    """Ordinary stationary fits keep their single optimizer stage."""
    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    alignment = tree.pcm.simulate_sequence_alignment(300, seed=1)
    real = module.minimize
    calls = []

    def record(*args, **kwargs):
        calls.append(kwargs["method"])
        return real(*args, **kwargs)

    monkeypatch.setattr(module, "minimize", record)
    module.fit_sequence_tree(tree, alignment)
    assert calls == ["L-BFGS-B"]
