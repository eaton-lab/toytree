"""Independent full NumPy likelihood checks of experimental edge factors."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("mix", ["constant", "invariant", "gamma"])
def test_factors_and_sweep(family, mix):
    """Compare each factored edge and monotone sweep with independent pruning."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate_numba import point, prepare_edge
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
    from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
    from toytree.infer.src.search._sequence_quartet_numba import factors, sweep, sweep_scored

    tree = toytree.tree("(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-"
    )
    options = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    mixture = (
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
        if mix == "invariant"
        else toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mix == "gamma"
        else None
    )
    cache = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=mixture, backend="numba"
    )
    ref = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=mixture, backend="numpy"
    )
    before = tree.write(dist_formatter="%.17g")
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
    for proposal in cache.neighborhoods():
        reference = LocalNNI(
            ref, proposal.u, proposal.v, proposal.clades, proposal.order
        )
        x = proposal.start.copy()
        matrices = compiled_transitions(model, x, constants[0])
        for edge in range(5):
            left, right, logs = factors(
                tuple(proposal.sides),
                proposal.logs,
                np.array(proposal.order),
                matrices,
                edge,
            )
            coeff, scales = prepare_edge(
                left,
                right,
                logs,
                np.zeros_like(logs),
                np.sqrt(model._pi),
                model._eigenvectors,
            )
            data = (coeff, scales, left, right, *constants)
            for length in (0.0, 1e-12, 0.01, 0.5, 10.0):
                trial = x.copy()
                trial[edge] = length
                value, gradient, curvature = point(length, data)
                expected, deriv = reference.evaluate(trial, True)
                np.testing.assert_allclose(
                    value, -expected / cache.nsites, rtol=1e-12, atol=2e-12
                )
                if np.isfinite(value):
                    np.testing.assert_allclose(
                        gradient, -deriv[edge] / cache.nsites, rtol=1e-10, atol=2e-10
                    )
        fitted, calls, status = sweep(
            tuple(proposal.sides),
            proposal.logs,
            np.array(proposal.order),
            x,
            10.0,
            2,
            constants,
        )
        scored = sweep_scored(
            tuple(proposal.sides),
            proposal.logs,
            np.array(proposal.order),
            x,
            10.0,
            2,
            constants,
        )
        np.testing.assert_array_equal(scored[0], fitted)
        assert scored[1:3] == (calls, status)
        np.testing.assert_allclose(
            scored[3], reference.evaluate(x, False)[0], rtol=0, atol=1e-9
        )
        np.testing.assert_allclose(
            scored[4], reference.evaluate(fitted, False)[0], rtol=0, atol=1e-9
        )
        assert status == 0 and calls > 0
        assert np.all((fitted >= 0) & (fitted <= 10))
        assert (
            reference.evaluate(fitted, False)[0]
            >= reference.evaluate(x, False)[0] - 1e-9
        )
        np.testing.assert_array_equal(x, proposal.start)
    assert tree.write(dist_formatter="%.17g") == before
