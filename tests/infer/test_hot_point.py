"""Common mixture scales retain the log-space objective and its derivatives."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("mixture", ["gamma", "invariant", "constant"])
def test_hot_point_matches_reference(family, mixture):
    """Check every local edge at zero, tiny, ordinary, and long lengths."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate_numba import point, prepare_edge
    from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import (
        constant_point,
        prepare,
    )
    from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import (
        point as scaled_point,
    )
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
    from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
    from toytree.infer.src.search._sequence_quartet_numba import factors

    tree = toytree.tree("(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-"
    )
    opts = (
        {} if family in ("JC69", "K80") else {"base_frequencies": [0.1, 0.2, 0.3, 0.4]}
    )
    if family == "GTR":
        opts["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **opts)
    rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mixture == "gamma"
        else toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
        if mixture == "invariant"
        else None
    )
    cache = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=rates, backend="numba"
    )
    reference = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=rates, backend="numpy"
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
        oracle = LocalNNI(reference, local.u, local.v, local.clades, local.order)
        matrices = compiled_transitions(model, local.start, constants[0])
        for edge in range(5):
            left, right, scales = factors(
                tuple(local.sides), local.logs, np.asarray(local.order), matrices, edge
            )
            coeff, scales = prepare_edge(
                left,
                right,
                scales,
                np.zeros_like(scales),
                np.sqrt(model._pi),
                model._eigenvectors,
            )
            data = (coeff, scales, left, right, *constants)
            ready = prepare(data)
            for length in (0.0, 1e-12, 0.01, 0.5, 10.0):
                observed = (
                    constant_point(length, data)
                    if mixture == "constant"
                    else scaled_point(length, ready)
                )
                expected = point(length, data)
                np.testing.assert_allclose(observed, expected, atol=1e-8, rtol=1e-10)
                trial = local.start.copy()
                trial[edge] = length
                independent = oracle.evaluate(trial, False)[0]
                assert -observed[0] * cache.nsites == pytest.approx(
                    independent, abs=1e-8
                )


def test_dominant_invariant_category_falls_back():
    """A zero dominant category must not erase a tiny but finite category."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate_numba import point, prepare_edge
    from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import (
        point as scaled_point,
    )
    from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import prepare

    model = toytree.infer.NucleotideModel()
    left = np.zeros((2, 1, 4))
    right = left.copy()
    left[:, :, 0] = 1
    right[:, :, 1] = 1
    scales = np.array([[0.0], [-900.0]])
    coeff, scales = prepare_edge(
        left,
        right,
        scales,
        np.zeros_like(scales),
        np.sqrt(model._pi),
        model._eigenvectors,
    )
    data = (
        coeff,
        scales,
        left,
        right,
        np.array([0.0, 2.0]),
        np.array([0.5, 0.5]),
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
        model._q,
        model._q @ model._q,
        np.array([1.0]),
        np.array([False]),
        1,
    )
    ready = prepare(data)
    assert ready[2][1, 0] == 0
    observed = scaled_point(0.1, ready)
    expected = point(0.1, data)
    assert np.isfinite(observed).all()
    np.testing.assert_array_equal(observed, expected)
