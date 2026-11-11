"""Experimental warm starts are owned by clades, never by transient indices."""

import numpy as np
import pytest


def test_seed_reuse_after_materialization_and_model_change():
    """Recompute candidate scores after topology materialization and model changes."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.search._nni_state import NNIState
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
    from validation.fast_search.clade_trials.refine import make_refiner

    tree = toytree.rtree.unittree(8, seed=19).unroot()
    for node in tree[:-1]:
        node._dist *= 0.1
    model = toytree.infer.NucleotideModel("HKY85", kappa=3, base_frequencies=[0.25] * 4)
    data = tree.pcm.simulate_sequence_alignment(200, model=model, seed=41)
    refine, stats = make_refiner()
    for iteration in range(3):
        model = toytree.infer.NucleotideModel(
            "HKY85", base_frequencies=[0.25] * 4, kappa=3 if iteration < 2 else 7
        )
        cache = EdgeLikelihoodCache(tree, data, model, backend="numba")
        locals_ = list(cache.neighborhoods())
        score = float(
            cache.edge_loglikelihood(locals_[0].u, locals_[0].v) @ cache.counts
        )
        for local in locals_:
            original = local.start.copy()
            lengths, actual, _ = refine(local, 10.0, score)
            independent = local.evaluate(lengths, False)[0]
            np.testing.assert_allclose(actual, independent, atol=1e-8, rtol=1e-10)
            np.testing.assert_array_equal(local.start, original)
        if iteration == 1:
            assert stats["reused"] > 0
        tree = NNIState(tree).materialize()
    assert stats["reused"] + stats["rejected"] == 2 * len(locals_)
