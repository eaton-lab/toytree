"""Check cached factors and lazy derivatives against the unchanged kernels."""

import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache, edge_data
from toytree.infer.src.likelihood._sequence_coordinate_numba import point as cached_point
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_quartet_numba import sweep_scored as cached_sweep
from validation.inference_cleanup.import_snapshot import load_snapshot
point = load_snapshot('validation.first_fit_profile.reference_coordinate').point
from validation.inference_cleanup.import_snapshot import load_snapshot
reference_sweep = load_snapshot('validation.screen_score_reuse.reference_quartet').sweep

checks = 0
for family in ("JC69", "K80", "F81", "HKY85", "TN93", "GTR"):
    opts = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        opts["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **opts)
    for mix in (
        None,
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.7),
    ):
        tree = toytree.tree("(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);")
        alignment = toytree.Alignment.from_string(
            ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-"
        )
        cache = CoordinateCache(tree, alignment, model, rate_mixture=mix)
        for node in tree[:-1]:
            data = edge_data(cache, node.idx, node.up.idx)
            for length in (0.0, 1e-12, 0.01, 0.5, 10.0):
                np.testing.assert_allclose(
                    cached_point(length, data),
                    point(length, data),
                    rtol=1e-12,
                    atol=1e-12,
                )
                checks += 1
        cache = EdgeLikelihoodCache(
            tree, alignment, model, rate_mixture=mix, backend="numba"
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
        for proposal in cache.neighborhoods():
            for start in (
                proposal.start,
                np.zeros(5),
                np.full(5, 1e-12),
                np.full(5, 10.0),
            ):
                for sweeps in (0, 1, 2):
                    args = (
                        tuple(proposal.sides),
                        proposal.logs,
                        np.asarray(proposal.order),
                        start,
                        10.0,
                        sweeps,
                        constants,
                    )
                    a = reference_sweep(*args)
                    b = cached_sweep(*args)
                    np.testing.assert_array_equal(a[0], b[0])
                    assert a[1:] == b[1:3]
                    if sweeps:
                        np.testing.assert_allclose(
                            b[3], proposal.evaluate(start, False)[0], rtol=0, atol=1e-9
                        )
                        np.testing.assert_allclose(
                            b[4], proposal.evaluate(b[0], False)[0], rtol=0, atol=1e-9
                        )
                    else:
                        assert np.isnan(b[3]) and np.isnan(b[4])
                    checks += 1

print(
    f"{checks} point/sweep comparisons passed "
    "across six models and three rate mixtures."
)
