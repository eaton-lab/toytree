"""Array-state transactions, optional kernels and independent reference NNI checks."""

import builtins
from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

import toytree
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
ReferenceCache = load_snapshot('validation.nni_engine.reference_nni').EdgeLikelihoodCache


@pytest.fixture
def example():
    """Include partial ambiguity, missing sites and unequal short edges."""
    tree = toytree.tree("((a:.000001,b:.2):.05,(c:.15,d:.1):.3,e:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTNRYAA\n>b\nATGTNAYAA\n>c\nGCGTNRCAA\n>d\nGCTTNGCAA\n>e\nGCTANRCAA\n"
    )
    return tree, alignment


@pytest.mark.parametrize("backend", ["numpy", "numba"])
@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "mixture",
    [
        None,
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.7),
    ],
)
@pytest.mark.parametrize("ambiguity", ["likelihood", "missing"])
def test_backends_match_reference(example, backend, family, mixture, ambiguity):
    """Compare every proposal's math and constructed tree with frozen code."""
    if backend == "numba":
        pytest.importorskip("numba")
    tree, alignment = example
    opts = (
        {}
        if family in ("JC69", "K80")
        else {"base_frequencies": [0.3, 0.2, 0.15, 0.35]}
    )
    if family == "GTR":
        opts["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **opts)
    cache = EdgeLikelihoodCache(
        tree, alignment, model, ambiguity, mixture, backend=backend
    )
    ref = ReferenceCache(tree, alignment, model, ambiguity, mixture)
    for actual, expected in zip(cache.neighborhoods(), ref.neighborhoods()):
        assert (actual.u, actual.v, actual.clades, actual.order) == (
            expected.u,
            expected.v,
            expected.clades,
            expected.order,
        )
        lengths = actual.start * 1.3
        a, ag = actual.evaluate(lengths)
        if backend == "numba":
            assert all(x is y for x, y in zip(actual._compiled_sides, actual.sides))
        b, bg = expected.evaluate(lengths)
        assert_allclose(a, b, rtol=0, atol=1e-11)
        assert_allclose(ag, bg, rtol=1e-6, atol=2e-7)
        candidate = cache.materialize(actual, lengths)
        other = ref.materialize(expected, lengths)
        assert candidate.write(dist_formatter="%.17g") == other.write(
            dist_formatter="%.17g"
        )
        independent = toytree.infer.sequence_tree_loglikelihood(
            candidate, alignment, model=model, ambiguity=ambiguity, rate_mixture=mixture
        )
        assert_allclose(a, independent, rtol=0, atol=1e-11)
        assert_allclose(actual.evaluate(lengths)[0], a, atol=1e-11)


def test_trial_rolls_back_without_node_work(example, monkeypatch):
    """Trial and failed commit restore bytes/version without touching Nodes."""
    tree, _ = example
    state = NNIState(tree)
    proposal = next(state.proposals())
    original = state._adjacency.copy(), state._lengths.copy()
    before = tree.write()

    def forbidden(*args, **kwargs):
        raise AssertionError("Node/tree operation inside array trial")

    monkeypatch.setattr(toytree.ToyTree, "_update", forbidden)
    monkeypatch.setattr(toytree.ToyTree, "copy", forbidden)
    monkeypatch.setattr(toytree.Node, "__init__", forbidden)
    for commit in (False, True):
        with pytest.raises(RuntimeError, match="failed trial"):
            with state.trial(proposal, np.ones(5), commit=commit):
                assert state.version == 1
                raise RuntimeError("failed trial")
        assert state.version == 0
        assert_array_equal(state._adjacency, original[0])
        assert_array_equal(state._lengths, original[1])
    assert tree.write() == before


def test_commit_and_cache_invalidation(example):
    """No stale directional likelihood may survive topology/length/model edits."""
    tree, alignment = example
    cache = EdgeLikelihoodCache(tree, alignment)
    local = next(cache.neighborhoods())
    with cache.state.trial(local.proposal, local.start, commit=True):
        with pytest.raises(ToytreeError, match="Stale"):
            local.evaluate(local.start)
    with pytest.raises(ToytreeError, match="Stale"):
        local.evaluate(local.start)
    with pytest.raises(ToytreeError, match="stale"):
        with cache.state.trial(local.proposal, local.start):
            pass
    for kind in ("length", "model", "mixture", "explicit"):
        cache = EdgeLikelihoodCache(tree, alignment)
        local = next(cache.neighborhoods())
        if kind == "length":
            cache.state.set_length(local.u, local.v, 0.5)
        elif kind == "model":
            cache.model = toytree.infer.NucleotideModel("K80")
        elif kind == "mixture":
            cache.mixture = toytree.infer.SiteRateMixture([0.5, 1.5], [0.5, 0.5])
        else:
            cache.invalidate()
        with pytest.raises(ToytreeError, match="Stale"):
            local.evaluate(local.start)


def test_trial_validation_and_materialize_failure(example, monkeypatch):
    """Invalid/foreign descriptors and failed construction leave no partial edit."""
    tree, alignment = example
    cache = EdgeLikelihoodCache(tree, alignment)
    local = next(cache.neighborhoods())
    state = cache.state
    before = state._adjacency.copy()
    for proposal in (
        replace(local.proposal, owner=object()),
        replace(local.proposal, clades=(0, 0, 1, 2)),
    ):
        with pytest.raises(ToytreeError):
            with state.trial(proposal, local.start):
                pass
    for lengths in ([1, 2], [-1] * 5, [np.inf] * 5, [np.nan] * 5):
        with pytest.raises(ToytreeError):
            with state.trial(local.proposal, lengths):
                pass
    with state.trial(local.proposal, local.start):
        with pytest.raises(ToytreeError):
            with state.trial(local.proposal, local.start):
                pass
    original = state.materialize
    monkeypatch.setattr(
        state,
        "materialize",
        lambda: (_ for _ in ()).throw(RuntimeError("construction")),
    )
    with pytest.raises(RuntimeError, match="construction"):
        cache.materialize(local, local.start)
    assert_array_equal(state._adjacency, before)
    assert state.version == 0 and not state._trial
    monkeypatch.setattr(state, "materialize", original)
    assert np.isfinite(local.evaluate(local.start)[0])
    assert not state.neighbors(0).flags.writeable


def test_materialized_features_are_independent(example):
    """Copy tip aliases and node/tree references into the new output graph."""
    tree, _ = example
    data = [1, 2]
    tree[0].payload = {"values": data, "node": tree[1], "tree": tree}
    tree[1].payload = data
    state = NNIState(tree)
    result = state.materialize()
    # Multi-query results do not promise query order.
    a = result.get_nodes("a")[0]
    b = result.get_nodes("b")[0]
    assert a.payload["values"] is b.payload
    assert b.payload is not data
    assert a.payload["node"] is b
    assert a.payload["tree"] is result
    assert all(not n.name for n in result[result.ntips :])
    assert set(tree).isdisjoint(result)


def test_backend_selection_and_missing_optional_dependency(example, monkeypatch):
    """NumPy never imports Numba; explicit unavailable requests fail clearly."""
    tree, alignment = example
    original = builtins.__import__

    def importing(name, *args, **kwargs):
        if name.endswith("_sequence_nni_numba") or name.startswith("numba"):
            raise ImportError("unavailable")
        return original(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", importing)
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numpy")
    assert EdgeLikelihoodCache(tree, alignment).backend == "numpy"
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numba")
    with pytest.raises(ToytreeError, match="acceleration"):
        EdgeLikelihoodCache(tree, alignment)
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "invalid")
    with pytest.raises(ToytreeError, match="must be"):
        EdgeLikelihoodCache(tree, alignment)
