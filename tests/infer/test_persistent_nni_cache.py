"""Directional cache retention and transactional local topology changes."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.utils import ToytreeError


@pytest.mark.parametrize("backend", ["numpy", "numba"])
@pytest.mark.parametrize("gamma", [False, True])
def test_repeated_commits(backend, gamma, monkeypatch):
    """Repeated moves preserve scores, reuse inward arrays, and reject old locals."""
    if backend == "numba":
        pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.rtree.unittree(12, seed=19).unroot()
    for node in tree[:-1]:
        node._dist *= 0.1
    alignment = tree.pcm.simulate_sequence_alignment(nsites=100, seed=71)
    rates = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    cache = EdgeLikelihoodCache(tree, alignment, rate_mixture=rates, backend=backend)
    original = tree.write()
    rng = np.random.default_rng(17)
    for _ in range(8):
        locals_ = list(cache.neighborhoods())
        local = locals_[rng.integers(len(locals_))]
        incoming = [
            cache.messages[c, p]
            for c, p in zip(local.clades, (local.u, local.u, local.v, local.v))
        ]
        values = rng.uniform(0.001, 0.5, 5)
        expected = local.evaluate(values, False)[0]
        cache.commit_local(local, values)
        for idx, clade in enumerate(local.clades):
            parent = (local.u, local.v)[local.order.index(idx) // 2]
            assert cache.messages[clade, parent] is incoming[idx]
        for old in locals_:
            with pytest.raises(ToytreeError, match="Stale"):
                old.evaluate(old.start)
        result = cache.materialize()
        checked = toytree.infer.sequence_tree_loglikelihood(
            result,
            alignment,
            rate_mixture=rates,
        )
        np.testing.assert_allclose(checked, expected, rtol=0, atol=1e-8)
        for source in range(len(cache.state.nodes)):
            for target in cache.state.neighbors(source):
                score = cache.edge_loglikelihood(source, target) @ cache.counts
                np.testing.assert_allclose(score, checked, rtol=0, atol=1e-8)
        assert len(cache.messages) == 2 * (result.nnodes - 1)
        assert len(cache.transitions) <= result.nnodes - 1
    assert tree.write() == original


def test_refresh_failure_rolls_back(monkeypatch):
    """Failed refresh restores the same graph and buffer objects, then can retry."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
    data = {name: "ACGT" for name in tree.get_tip_labels()}
    cache = EdgeLikelihoodCache(tree, data, backend="numpy")
    local = next(cache.neighborhoods())
    messages, transitions = cache.messages, cache.transitions
    graph = cache.graph
    original = cache._message

    def fail(*args):
        raise ToytreeError("injected arithmetic failure")

    monkeypatch.setattr(cache, "_message", fail)
    with pytest.raises(ToytreeError, match="injected"):
        cache.commit_local(local, local.start)
    assert cache.messages is messages
    assert cache.transitions is transitions
    assert cache.graph == graph
    assert cache._version == cache.state.version == 0
    monkeypatch.setattr(cache, "_message", original)
    cache.commit_local(local, local.start)
    assert cache.state.version == 1


@pytest.mark.parametrize("commit", [False, True])
def test_batch_actual_scores_and_rollback(commit, monkeypatch):
    """Disjoint edits can interact; score their joint tree and restore on rejection."""
    from toytree.infer.src.search._sequence_nni_batch import compatible_proposals

    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.rtree.unittree(20, seed=17).unroot()
    data = tree.pcm.simulate_sequence_alignment(nsites=60, seed=19)
    cache = EdgeLikelihoodCache(tree, data, backend="numpy")
    items = [(0, local, local.start * 0.8, {}) for local in cache.neighborhoods()]
    moves = [(item[1], item[2]) for item in compatible_proposals(items)]
    assert len(moves) > 1
    original = cache.graph
    original_messages = cache.messages
    expected_tree = cache.materialize_batch(moves)
    expected = toytree.infer.sequence_tree_loglikelihood(expected_tree, data)
    with cache.trial_moves(moves, commit=commit):
        for u in range(len(cache.state.nodes)):
            for v in cache.state.neighbors(u):
                actual = cache.edge_loglikelihood(u, v) @ cache.counts
                np.testing.assert_allclose(actual, expected, atol=1e-8, rtol=0)
    if not commit:
        assert cache.graph == original
        assert cache.messages is original_messages
    else:
        assert cache.graph != original
        checked = toytree.infer.sequence_tree_loglikelihood(cache.materialize(), data)
        np.testing.assert_allclose(checked, expected, atol=1e-8, rtol=0)


def test_batch_caller_failure_rolls_back(monkeypatch):
    """Failed caller-side acceptance restores even a requested committed batch."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
    cache = EdgeLikelihoodCache(tree, dict.fromkeys("abcd", "ACGT"), backend="numpy")
    local = next(cache.neighborhoods())
    before = cache.graph
    messages = cache.messages
    with pytest.raises(ToytreeError, match="acceptance"):
        with cache.trial_moves([(local, local.start)], commit=True):
            raise ToytreeError("acceptance failed")
    assert cache.graph == before
    assert cache.messages is messages
    assert cache.state.version == cache._version == 0


@pytest.mark.parametrize("seed", [17, 29, 41])
@pytest.mark.parametrize("gamma", [False, True])
def test_shared_flanks_commute(monkeypatch, seed, gamma):
    """Distinct centers may update different slots of a shared flank safely."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.rtree.unittree(20, seed=seed).unroot()
    data = tree.pcm.simulate_sequence_alignment(60, seed=19)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    cache = EdgeLikelihoodCache(tree, data, rate_mixture=mixture, backend="numpy")
    locals_ = list(cache.neighborhoods())
    pair = None
    for first in locals_:
        for second in locals_:
            c1, c2 = {first.u, first.v}, {second.u, second.v}
            n1, n2 = c1 | set(first.clades), c2 | set(second.clades)
            if n1 & n2 and not c1 & n2 and not c2 & n1:
                pair = [first, second]
                break
        if pair:
            break
    assert pair is not None
    moves = [(local, local.start * 0.8) for local in pair]
    with pytest.raises(ToytreeError, match="Overlapping"):
        with cache.trial_moves(moves):
            pass
    graphs, scores = [], []
    for group in (moves, moves[::-1]):
        with cache.trial_moves(group, shared_flanks=True):
            graphs.append(cache.graph)
            u, v = pair[0].u, pair[0].v
            score = cache.edge_loglikelihood(u, v) @ cache.counts
            expected = toytree.infer.sequence_tree_loglikelihood(
                cache.materialize(), data, rate_mixture=mixture
            )
            np.testing.assert_allclose(score, expected, atol=1e-8, rtol=0)
            scores.append(score)
    assert graphs[0] == graphs[1]
    np.testing.assert_allclose(scores[0], scores[1], atol=1e-8, rtol=0)
