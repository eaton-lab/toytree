"""Local NNI short-branch verification and empirical regression."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import toytree
from toytree.infer.src.search import _sequence_nni as module
from toytree.utils import ToytreeError


def local_problem(bias=0.0):
    """Construct a short-branch objective with an independently known minimum."""
    optimum = np.full(5, 0.00105)

    def evaluate(x, gradient=True):
        value = np.sum(-0.001 * np.log(x) + 0.001 / optimum * (x - optimum))
        grad = -0.001 / x + 0.001 / optimum + bias
        return -value, -grad if gradient else None

    return SimpleNamespace(
        start=optimum,
        cache=SimpleNamespace(nsites=1),
        evaluate=evaluate,
        # Synthetic scalar objective has no topology or proposal to invalidate.
        _assert_current=lambda: None,
    )


def test_short_branch_local_fit():
    """Accept the known optimum despite short-branch curvature."""
    local = local_problem()
    lengths, score = module.LocalNNI.fit(local, 10, 500, 1e-6)
    np.testing.assert_allclose(lengths, local.start, atol=1e-10)
    assert np.isfinite(score)


def test_unresolved_derivative_is_rejected(monkeypatch):
    """Reject unconverged independent estimates even at the true optimum."""
    original = module.adaptive_derivative

    def unresolved(*args, **kwargs):
        result = original(*args, **kwargs)
        result["converged"] = False
        return result

    monkeypatch.setattr(module, "adaptive_derivative", unresolved)
    with pytest.raises(ToytreeError, match="verification failed"):
        module.LocalNNI.fit(local_problem(), 10, 500, 1e-6)


def test_incorrect_analytic_score_is_rejected(monkeypatch):
    """Reject a wrong score despite reported optimizer success."""
    # Simulate a solver reporting success at a point with a wrong analytic score.
    from scipy.optimize import OptimizeResult

    local = local_problem(bias=2e-5)
    monkeypatch.setattr(
        module,
        "minimize",
        lambda *a, **k: OptimizeResult(
            x=local.start,
            success=True,
            fun=-local.evaluate(local.start)[0],
            jac=np.zeros(5),
        ),
    )
    with pytest.raises(ToytreeError, match="verification failed"):
        module.LocalNNI.fit(local, 10, 500, 1e-6)


def test_woodmouse_search_retains_verified_budget_endpoint():
    """Pass the empirical failure and independently rescore the budget endpoint."""
    path = (
        Path(__file__).resolve().parents[2]
        / "validation/inference_release/woodmouse.fasta"
    )
    alignment = toytree.io.read_alignment(path, format="fasta")
    before = alignment.to_numpy()
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    with pytest.warns(RuntimeWarning, match="max_refits"):
        result = toytree.infer.infer_likelihood_tree(
            alignment,
            model=model,
            search_kwargs=dict(
                max_evaluations=100,
                max_refits=30,
                max_cycles=3,
                verify_neighbors=True,
            ),
            full=True,
        )
    assert result["summary"]["stop_reason"] == "max_refits"
    assert result["summary"]["proposals"] > 5
    assert not result["search"]["errors"]
    score = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        alignment,
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert score == pytest.approx(result["summary"]["log_likelihood"], abs=1e-7)
    assert score > -1759.4588502683512
    np.testing.assert_array_equal(before, alignment.to_numpy())
