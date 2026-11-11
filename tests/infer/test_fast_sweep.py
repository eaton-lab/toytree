"""Intermediate array-based refinement must agree with independent full pruning."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.utils import ToytreeError


@pytest.mark.parametrize("gamma", [False, True])
@pytest.mark.parametrize("family", ["JC69", "HKY85", "GTR"])
def test_sweep_scores_and_reuse(gamma, family, monkeypatch):
    """Reuse buffers across NNI rounds, checking all edge scores and ownership."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_sweep import CacheSweep

    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.rtree.unittree(8, seed=19).unroot()
    for node in tree[:-1]:
        node._dist *= 0.1
    kwargs = {} if family == "JC69" else dict(base_frequencies=[0.3, 0.2, 0.1, 0.4])
    if family == "GTR":
        kwargs["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **kwargs)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    data = tree.pcm.simulate_sequence_alignment(60, model=model, seed=42)
    original = tree.write()
    cache = EdgeLikelihoodCache(
        tree, data, model, rate_mixture=mixture, backend="numba"
    )
    worker = CacheSweep(cache)
    buffer = worker.state[6]
    for _ in range(3):
        report = worker.refine(10)
        assert report["log_likelihood"] >= report["initial_log_likelihood"]
        assert 1 <= report["sweeps"] <= 5
        actual = toytree.infer.sequence_tree_loglikelihood(
            cache.materialize(),
            data,
            model=model,
            rate_mixture=mixture,
        )
        np.testing.assert_allclose(actual, report["log_likelihood"], atol=1e-8, rtol=0)
        for u in range(len(cache.state.nodes)):
            for v in cache.state.neighbors(u):
                score = cache.edge_loglikelihood(u, v) @ cache.counts
                np.testing.assert_allclose(score, actual, atol=1e-8, rtol=0)
        local = next(cache.neighborhoods())
        cache.commit_local(local, local.start)
        assert worker.state[6] is buffer
    assert tree.write() == original


def test_failed_sweep_preserves_checkpoint(monkeypatch):
    """Failed compiled work cannot partially change the persistent cache."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_fast_sweep as module

    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
    cache = EdgeLikelihoodCache(tree, dict.fromkeys("abcd", "ACGT"), backend="numba")
    worker = module.CacheSweep(cache)
    graph = cache.graph
    messages = cache.messages

    def fail(order, upper, state, constants):
        state[11].fill(1.0)
        return 17, 1

    monkeypatch.setattr(module, "sweep", fail)
    with pytest.raises(ToytreeError) as caught:
        worker.refine(10)
    assert caught.value.evaluations == 17
    assert cache.graph == graph
    assert cache.messages is messages
    assert cache.state.version == cache._version == 0
