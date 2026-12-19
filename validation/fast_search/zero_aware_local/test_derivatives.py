"""Compare rescaled and zero-preserving probabilities and branch derivatives."""

import numpy as np
import pytest
import toytree


@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
def test_zero_preserving_factors_match_rescaled_derivatives(mixture):
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate_numba import point
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
    from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
    from validation.fast_search.zero_aware_local.refine import factors, transform

    model = toytree.infer.NucleotideModel(
        "GTR", base_frequencies=[0.1, 0.2, 0.3, 0.4],
        exchangeabilities=[1, 3, 2, 0.7, 4, 1],
    )
    rates = (toytree.infer.SiteRateMixture.discrete_gamma(0.7)
             if mixture == "gamma" else
             toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
             if mixture == "invariant" else None)
    tree = toytree.tree("((a:0,b:0.2):0,c:0.1,d:0.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTRN-\n>b\nACGTGN-\n>c\nTCGTNN-\n>d\nTCGTCN-",
    )
    cache = EdgeLikelihoodCache(tree, alignment, model, rate_mixture=rates, backend="numba")
    independent = EdgeLikelihoodCache(tree, alignment, model, rate_mixture=rates, backend="numpy")
    inputs = (np.asarray(cache.mixture.rates), np.asarray(cache.mixture.weights),
              model._eigenvalues, model._eigenvectors, model._pi, model._q,
              model._q @ model._q, cache.counts, cache.unknown, cache.nsites)
    for local in cache.neighborhoods():
        oracle = LocalNNI(independent, local.u, local.v, local.clades, local.order)
        sides = tuple(local.sides)
        matrices = compiled_transitions(model, local.start, inputs[0])
        contrib = np.empty((4, *sides[0].shape))
        for edge in range(4):
            assert np.all(transform(sides[edge], matrices[edge], contrib[edge]) >= 1e-16)
        for target in range(5):
            arguments = []
            for skip in (False, True):
                left, right, coeff = (np.empty_like(sides[0]) for _ in range(3))
                scales = np.empty_like(local.logs)
                factors(sides, local.logs, np.asarray(local.order), matrices,
                        contrib, target, np.sqrt(model._pi), model._eigenvectors,
                        left, right, scales, coeff, np.full(len(inputs[0]), skip))
                arguments.append((coeff, scales, left, right, *inputs))
            for length in (0.0, 1e-12, 0.05, 1.0):
                old, new = (point(length, data) for data in arguments)
                np.testing.assert_allclose(new, old, atol=1e-8, rtol=1e-10)
                if np.isfinite(new[0]):
                    trial = local.start.copy()
                    trial[target] = length
                    score, gradient = oracle.evaluate(trial, True)
                    assert -new[0] * cache.nsites == pytest.approx(score, abs=1e-8)
                    assert -new[1] * cache.nsites == pytest.approx(gradient[target], abs=1e-7, rel=1e-9)
