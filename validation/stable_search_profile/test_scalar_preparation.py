"""Scalar temporary-array changes preserve the complete compiled calculation."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("rates", [None, [0, 2], [0.1, 0.5, 1.0, 2.4]])
def test_scalar_preparation(family, rates):
    """Keep objectives, gradients, curvature and Newton work exactly unchanged."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache, edge_data
    from validation.stable_search_profile.candidate_coordinate import optimize, point
    from validation.inference_cleanup.import_snapshot import load_snapshot
    old_optimize = load_snapshot('validation.stable_search_profile.reference_coordinate').optimize
    from validation.inference_cleanup.import_snapshot import load_snapshot
    old_point = load_snapshot('validation.stable_search_profile.reference_coordinate').point

    opts = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        opts["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **opts)
    mixture = None if rates is None else toytree.infer.SiteRateMixture(rates)
    tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-"
    )
    cache = CoordinateCache(tree, alignment, model, rate_mixture=mixture)
    for node in tree[:-1]:
        data = edge_data(cache, node.idx, node.up.idx)
        for length in (0.0, 1e-12, 0.001, 0.1, 10.0):
            np.testing.assert_array_equal(point(length, data), old_point(length, data))
        np.testing.assert_array_equal(
            optimize(node.dist, 10.0, data), old_optimize(node.dist, 10.0, data)
        )
