"""Explicit screening policy, fallbacks, provenance, and independent scoring."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.utils import ToytreeError


def problem(monkeypatch):
    """Build a reproducible fitted-topology screening example."""
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "screen")
    tree = toytree.rtree.unittree(8, seed=12).unroot()
    for node in tree:
        node._dist *= 0.2
    tree._update()
    model = toytree.infer.NucleotideModel("JC69")
    alignment = tree.pcm.simulate_sequence_alignment(
        500, model=model, seed=8, return_type="alignment"
    )
    return tree, alignment, model


def test_policy_validation(monkeypatch):
    """Reject unknown policies and unavailable screening backends."""
    from toytree.infer.src.search._sequence_nni_backend import resolve_strategy

    monkeypatch.delenv("TOYTREE_NNI_STRATEGY", raising=False)
    assert resolve_strategy("numpy") == "checked"
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "screen")
    with pytest.raises(ToytreeError, match="requires"):
        resolve_strategy("numpy")
    assert resolve_strategy("numba") == "screen"
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "typo")
    with pytest.raises(ToytreeError, match="must be"):
        resolve_strategy("numba")


def test_screen_and_fallback(monkeypatch):
    """Preserve inputs and reject unsafe or stale screening state."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_quartet as module

    tree, alignment, model = problem(monkeypatch)
    before = tree.write(dist_formatter="%.17g")
    cache = EdgeLikelihoodCache(tree, alignment, model)
    local = next(cache.neighborhoods())
    original = module.sweep
    result = module.screen_candidate(local, 10)
    assert result is not None
    lengths, score = result
    candidate = cache.materialize(local, lengths)
    expected = toytree.infer.sequence_tree_loglikelihood(
        candidate, alignment, model=model
    )
    assert expected == pytest.approx(score, abs=1e-7)
    assert tree.write(dist_formatter="%.17g") == before
    for status in (1, 2):
        monkeypatch.setattr(
            module,
            "sweep",
            lambda *a, **k: (local.start.copy(), 1, status, np.nan, np.nan),
        )
        assert module.screen_candidate(local, 10) is None
    monkeypatch.setattr(
        module, "sweep", lambda *a, **k: (np.full(5, np.nan), 1, 0, np.nan, np.nan)
    )
    assert module.screen_candidate(local, 10) is None
    monkeypatch.setattr(module, "sweep", original)
    cache._screen_incumbent = -np.inf
    assert module.screen_candidate(local, 10) is None
    cache.invalidate()
    with pytest.raises(ToytreeError, match="Stale"):
        module.screen_candidate(local, 10)


def test_search_provenance_and_audit(monkeypatch):
    """Keep screened provenance and full-neighbor audit semantics."""
    pytest.importorskip("numba")
    tree, alignment, model = problem(monkeypatch)
    for audit in (False, True):
        result = toytree.infer.search_sequence_tree(
            tree,
            alignment,
            model=model,
            verify_neighbors=audit,
            max_rounds=10,
            max_evaluations=1000,
            max_refits=500,
            full=True,
        )
        assert not result["errors"]
        score = toytree.infer.sequence_tree_loglikelihood(
            result["tree"], alignment, model=model
        )
        assert score == pytest.approx(result["log_likelihood"], abs=1e-7)
        if audit:
            assert result["neighborhood_verified"]
        else:
            assert not result["neighborhood_verified"]
            assert "screened" in set(result["history"]["status"])


@pytest.mark.parametrize(
    "kind", ["ordinary", "flat", "threshold", "large", "nan", "infinite"]
)
def test_reused_score_fallback(monkeypatch, kind):
    """Close decisions use independent scores; invalid objectives cannot screen."""
    from types import SimpleNamespace

    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_quartet as module

    calls = []
    model = toytree.infer.NucleotideModel("JC69")
    initial, score, incumbent = -100.0, -99.0, -98.0
    if kind == "flat":
        score = initial + 1e-10
    elif kind == "threshold":
        score = incumbent - 1e-6 + 1e-10
    elif kind == "large":
        initial, incumbent = -1e10 - 10, -1e10
        score = incumbent - 2e-6
    elif kind == "nan":
        initial = np.nan
    elif kind == "infinite":
        score = -np.inf
    cache = SimpleNamespace(
        model=model,
        _assert_current=lambda: None,
        mixture=SimpleNamespace(rates=[1.0], weights=[1.0]),
        counts=np.ones(1),
        unknown=np.zeros(1, dtype=bool),
        nsites=1,
        _screen_incumbent=incumbent,
    )

    def evaluate(values, gradient):
        calls.append(values.copy())
        return (-100.0 if len(calls) == 1 else -101.0, None)

    local = SimpleNamespace(
        cache=cache,
        start=np.full(5, 0.1),
        sides=(),
        logs=np.zeros((1, 1)),
        order=(0, 1, 2, 3),
        evaluations=0,
        evaluate=evaluate,
    )
    monkeypatch.setattr(
        module, "sweep", lambda *args: (np.full(5, 0.2), 7, 0, initial, score)
    )
    result = module.screen_candidate(local, 10)
    if kind == "ordinary":
        assert result is not None and result[1] == score
        assert not calls
    elif kind in ("nan", "infinite"):
        assert result is None and not calls
    else:
        assert result is None  # Independent score decreased, so do not screen.
        assert len(calls) == 2
        np.testing.assert_array_equal(calls[0], local.start)
        np.testing.assert_array_equal(calls[1], np.full(5, 0.2))
    assert local.evaluations == 7
