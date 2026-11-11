"""Compiled sweeps preserve dependency invalidation and scalar work."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("rates", [None, [0, 2], [0.1, 0.5, 1.0, 2.4]])
def test_array_sweep(family, rates):
    """Compare whole sweeps and arbitrary edge updates with the Python cache."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache, edge_data
    from toytree.infer.src.likelihood._sequence_coordinate_numba import optimize
    from toytree.infer.src.search._sequence_sweep import ArraySweep
    from toytree.infer.src.search._sequence_sweep_numba import change, ensure
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    opts = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        opts["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **opts)
    mixture = None if rates is None else toytree.infer.SiteRateMixture(rates)
    tree = toytree.tree("(((a:.1,b:.2):.3,c:.1):.2,d:.2,e:.1):3;")
    original = tree.write(dist_formatter="%.17g")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nAGGTARN-"
    )
    context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
    ref = CoordinateCache(tree, None, backend="numpy", _context=context)
    lengths = np.array([n.dist for n in tree])
    cache = ArraySweep(tree, context, lengths.copy())
    for _ in range(3):
        count = 0
        for index in cache.order:
            node = tree[index]
            data = edge_data(ref, index, node.up.idx)
            length, work = optimize(lengths[index], 10.0, data)
            count += work
            ref.change(index, node.up.idx, length)
            lengths[index] = length
        actual = cache.run(10.0)
        assert actual == count
        np.testing.assert_array_equal(cache.state[-2], lengths)
    rng = np.random.default_rng(43)
    for _ in range(25):
        index = int(rng.integers(tree.nnodes - 1))
        length = float(rng.choice([0.0, 1e-12, 0.1, 0.5]))
        change(index, length, cache.state)
        ref.change(index, tree[index].up.idx, length)
        # Query all directions to expose stale paths, including unchanged flanks.
        for node in tree[:-1]:
            for direction, (u, v) in enumerate(
                ((node.idx, node.up.idx), (node.up.idx, node.idx))
            ):
                key = 2 * node.idx + direction
                assert ensure(key, cache.state, cache.constants) == 0
                values, scales = ref.ensure(u, v)
                np.testing.assert_array_equal(cache.state[6][key], values)
                np.testing.assert_array_equal(cache.state[7][key], scales)
    assert tree.write(dist_formatter="%.17g") == original


@pytest.mark.parametrize("shape", ["baltree", "imbtree"])
def test_deep_cache_and_precision_failure(shape):
    """Avoid recursive dependencies and retain explicit numerical failure checks."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache
    from toytree.infer.src.search._sequence_sweep import ArraySweep
    from toytree.infer.src.search._sequence_sweep_numba import change, ensure
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from toytree.utils import ToytreeError

    tree = getattr(toytree.rtree, shape)(128).unroot()
    alignment = {name: "ACGTN" for name in tree.get_tip_labels()}
    context = _SequencePruning(tree, alignment, None, "likelihood")
    cache = ArraySweep(tree, context, np.array([n.dist for n in tree]))
    reference = CoordinateCache(tree, None, backend="numpy", _context=context)
    for node in tree[:-1]:
        for key, (u, v) in enumerate(
            ((node.idx, node.up.idx), (node.up.idx, node.idx))
        ):
            target = 2 * node.idx + key
            assert ensure(target, cache.state, cache.constants) == 0
            values, scales = reference.ensure(u, v)
            np.testing.assert_array_equal(values, cache.state[6][target])
            np.testing.assert_array_equal(scales, cache.state[7][target])
    # Invalid transitions propagate to the Python wrapper, not a successful fit.
    change(0, np.inf, cache.state)
    with pytest.raises(ToytreeError, match="precision"):
        cache.run(10.0)
