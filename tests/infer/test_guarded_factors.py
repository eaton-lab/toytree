"""Reusing pendant transforms must preserve the scalar refinement algorithm."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
@pytest.mark.parametrize("length", [0.0, 1e-12, 0.1, 10.0])
def test_guarded_refinement_preserves_scores_and_boundaries(mixture, length):
    """Every coordinate refresh and rollback preserves the reference result."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_local_numba import refine as retained
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
    from validation.inference_cleanup.import_snapshot import load_snapshot
    original = load_snapshot('validation.fast_search.combined_acceleration.reference_local').refine

    tree = toytree.tree("(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);")
    for node in tree[:-1]:
        node._dist = length
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=[0.1, 0.2, 0.3, 0.4],
        exchangeabilities=[1, 3, 2, 0.7, 4, 1],
    )
    rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mixture == "gamma"
        else toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
        if mixture == "invariant"
        else None
    )
    # Matching observations make exactly zero branches a finite boundary case.
    alignment = toytree.Alignment.from_string(
        ">a\nACGTRN-\n>b\nACGTRN-\n>c\nACGTRN-\n>d\nACGTRN-\n>e\nACGTRN-"
    )
    cache = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=rates, backend="numba"
    )
    constants = (
        np.asarray(cache.mixture.rates),
        np.asarray(cache.mixture.weights),
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
        model._q,
        model._q @ model._q,
        cache.counts,
        cache.unknown,
        cache.nsites,
    )
    for local in cache.neighborhoods():
        sides = tuple(local.sides)
        before = [x.copy() for x in sides]
        initial = local.evaluate(local.start, False)[0]
        for incumbent in (initial - 100, initial + 100):
            args = (
                sides,
                local.logs,
                np.asarray(local.order),
                local.start,
                10.0,
                incumbent,
                constants,
            )
            old, new = original(*args), retained(*args)
            np.testing.assert_allclose(new[0], old[0], atol=1e-8, rtol=1e-8)
            assert new[1] == pytest.approx(old[1], abs=1e-8)
            assert new[3] == old[3]
            full_score = toytree.infer.sequence_tree_loglikelihood(
                cache.materialize(local, new[0]),
                alignment,
                model=model,
                rate_mixture=rates,
            )
            assert new[1] == pytest.approx(full_score, abs=1e-8)
        for a, b in zip(sides, before):
            np.testing.assert_array_equal(a, b)
