"""Reusable coordinate buffers preserve directional scores after edge changes."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("family", ["JC69", "HKY85", "GTR"])
@pytest.mark.parametrize("variable", [False, True])
def test_buffer_reuse_and_projection(family, variable):
    """Compare repeated updates with the independent previous allocation path."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache, edge_data
    from validation.inference_cleanup.import_snapshot import load_snapshot
    ReferenceCache = load_snapshot('validation.coordinate_preparation.reference').CoordinateCache
    from validation.inference_cleanup.import_snapshot import load_snapshot
    reference_data = load_snapshot('validation.coordinate_preparation.reference').edge_data

    tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-"
    )
    options = {} if family == "JC69" else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    mixture = toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]) if variable else None
    cache = CoordinateCache(tree, alignment, model, rate_mixture=mixture)
    reference = ReferenceCache(tree, alignment, model, rate_mixture=mixture)
    allocated = {
        key: tuple(id(v) for v in pair) for key, pair in cache._buffers.items()
    }
    assert len(allocated) == 2 * (tree.nnodes - 1)
    original = tree.write(dist_formatter="%.17g")
    rng = np.random.default_rng(42)
    for _ in range(30):
        child = int(rng.integers(tree.nnodes - 1))
        parent = tree[child].up.idx
        length = float(rng.uniform(0.01, 0.5))
        cache.change(child, parent, length)
        reference.change(child, parent, length)
        target = int(rng.integers(tree.nnodes - 1))
        actual = edge_data(cache, target, tree[target].up.idx)
        expected = reference_data(reference, target, tree[target].up.idx)
        for a, b in zip(actual[:4], expected[:4]):
            np.testing.assert_allclose(a, b, rtol=1e-13, atol=1e-14)
        assert allocated == {
            key: tuple(id(v) for v in pair) for key, pair in cache._buffers.items()
        }
    assert tree.write(dist_formatter="%.17g") == original

    cache.invalidate()
    assert not cache._buffers
    assert not cache.messages
