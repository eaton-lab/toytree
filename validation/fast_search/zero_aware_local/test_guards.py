"""Boundary and independent likelihood checks for zero-aware flank scaling."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("small", [0.0, 1e-80, 1e-64, 1e-20, 1e-16, 0.5])
def test_transform_preserves_zeros_but_detects_small_positive_values(small):
    pytest.importorskip("numba")
    from validation.fast_search.zero_aware_local.refine import transform

    side = np.array([[[1.0, small, 0.0, 0.0]]])
    output = np.empty_like(side)
    minimum = transform(side, np.eye(4)[None], output)
    np.testing.assert_array_equal(output, side)
    if small == 0:
        assert minimum[0] == 1
    elif small < 1e-64:
        assert minimum[0] == 0
    else:
        assert minimum[0] == small


@pytest.mark.parametrize("invalid", [-1.0, np.nan, np.inf, 1.1, 1e-70])
def test_guard_rejects_invalid_or_fragile_sources(invalid):
    pytest.importorskip("numba")
    from validation.fast_search.zero_aware_local.refine import transform

    # Mixing with ordinary values can hide a tiny or invalid input in a minimum.
    side = np.array([[[1.0, invalid, 1.0, 1.0]]])
    output = np.empty_like(side)
    assert transform(side, np.full((1, 4, 4), 0.25), output)[0] == 0


def constants(cache):
    model = cache.model
    return (np.asarray(cache.mixture.rates), np.asarray(cache.mixture.weights),
            model._eigenvalues, model._eigenvectors, model._pi, model._q,
            model._q @ model._q, cache.counts, cache.unknown, cache.nsites)


@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
@pytest.mark.parametrize("seed", [3, 19, 29])
def test_sampled_sparse_neighborhoods_keep_improving_proposals(mixture, seed):
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
    from validation.inference_cleanup.import_snapshot import load_snapshot
    original = load_snapshot('validation.fast_search.zero_aware_local.reference').refine
    from validation.fast_search.zero_aware_local.refine import refine

    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.15, 0.35],
    )
    rates = (toytree.infer.SiteRateMixture.discrete_gamma(0.7)
             if mixture == "gamma" else
             toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
             if mixture == "invariant" else None)
    tree = toytree.rtree.unittree(12, seed=seed).unroot()
    for node in tree[:-1]:
        node._dist *= 0.2
    for node in tree[:tree.ntips:4]:
        node._dist = 0.0
    alignment = tree.pcm.simulate_sequence_alignment(
        150, model=model, rate_mixture=rates, seed=seed, return_type="alignment",
    )
    start = tree.mod.move_nni_n(n=2, mode="walk", seed=seed)
    cache = EdgeLikelihoodCache(start, alignment, model, rate_mixture=rates, backend="numba")
    inputs = constants(cache)
    proposals = list(cache.neighborhoods())
    first = proposals[0]
    incumbent = float(cache.edge_loglikelihood(first.u, first.v) @ cache.counts)
    for local in proposals:
        args = (tuple(local.sides), local.logs, np.asarray(local.order), local.start,
                10.0, incumbent, inputs)
        old = original(*args)
        new = refine(*args)
        assert new[3] == old[3] == 0
        independent = toytree.infer.sequence_tree_loglikelihood(
            cache.materialize(local, new[0]), alignment, model=model, rate_mixture=rates,
        )
        assert new[1] == pytest.approx(independent, abs=1e-7)
        if old[1] > incumbent + 1e-6:
            assert new[1] > incumbent + 1e-6
            assert new[1] >= old[1] - 1e-6


@pytest.mark.parametrize("unobserved", [False, True])
def test_zero_factors_do_not_invent_a_finite_likelihood(unobserved):
    pytest.importorskip("numba")
    from validation.fast_search.zero_aware_local.refine import refine

    model = toytree.infer.NucleotideModel()
    sides = tuple(np.zeros((1, 3, 4)) for _ in range(4))
    counts = np.ones(3)
    inputs = (np.ones(1), np.ones(1), model._eigenvalues, model._eigenvectors,
              model._pi, model._q, model._q @ model._q, counts,
              np.full(3, unobserved), 3)
    result = refine(sides, np.zeros((1, 3)), np.arange(4), np.full(5, 0.1),
                    10.0, -100.0, inputs)
    if unobserved:
        assert result[3] == 0 and result[1] == 0
    else:
        assert result[3] != 0
        assert not np.isfinite(result[1])


@pytest.mark.parametrize("prior", [1e-18, 0.1])
def test_tiny_positive_lengths_and_extreme_prior_keep_reference_result(prior):
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
    from validation.inference_cleanup.import_snapshot import load_snapshot
    original = load_snapshot('validation.fast_search.zero_aware_local.reference').refine
    from validation.fast_search.zero_aware_local.refine import refine

    tree = toytree.tree("((a:1e-30,b:1e-30):1e-30,c:1e-30,d:1e-30);")
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[prior, 0.2, 0.3, 0.5-prior],
    )
    data = toytree.Alignment.from_string(
        ">a\nCCGTN\n>b\nCCGTN\n>c\nCCGTN\n>d\nCCGTN",
    )
    cache = EdgeLikelihoodCache(tree, data, model, backend="numba")
    for local in cache.neighborhoods():
        args = (tuple(local.sides), local.logs, np.asarray(local.order), local.start,
                10.0, -1e6, constants(cache))
        old, new = original(*args), refine(*args)
        np.testing.assert_array_equal(old[0], new[0])
        np.testing.assert_array_equal(old[1:], new[1:])
