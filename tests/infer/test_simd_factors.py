"""Reusing pendant transforms must preserve the scalar refinement algorithm."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
@pytest.mark.parametrize("length", [0.0, 1e-12, 0.1, 10.0])
def test_simd_refinement_preserves_scores_and_boundaries(mixture, length):
    """Every coordinate refresh and rollback preserves the reference result."""
    pytest.importorskip("numba")
    from validation.fast_search.simd_factors.refine import refine as retained
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
    from toytree.infer.src.search._sequence_fast_local_numba import (
        refine as original,
    )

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
            np.testing.assert_array_equal(new[0], old[0])
            assert new[1:] == old[1:]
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


def test_simd_projection_matches_ordered_scalar_arithmetic():
    """Check signed dense projections independently, including unaligned views."""
    pytest.importorskip('numba')
    from numba import njit
    from validation.fast_search.simd_factors.vector import project

    @njit
    def apply(left, right, output, roots, rows):
        for cat in range(left.shape[0]):
            for site in range(left.shape[1]):
                project(left, right, output, cat, site, roots, rows)

    rng = np.random.default_rng(715)
    # Offset by one double: vector code must not require 32-byte alignment.
    left = rng.normal(size=4 * 31 * 4 + 1)[1:].reshape(4, 31, 4)
    right = rng.normal(size=left.shape)
    roots = tuple(np.sqrt([.1, .2, .3, .4]))
    matrix = rng.normal(size=(4, 4))
    output = np.empty_like(left)
    apply(left, right, output, roots, tuple(matrix.ravel()))
    expected = np.empty_like(left)
    for cat in range(4):
        for site in range(31):
            for eigen in range(4):
                a = b = 0.0
                for state in range(4):
                    a += (left[cat, site, state] * roots[state]) * matrix[state, eigen]
                    b += (right[cat, site, state] * roots[state]) * matrix[state, eigen]
                expected[cat, site, eigen] = a * b
    np.testing.assert_array_equal(output, expected)
