"""Node-distance contracts, with independent graph and exact sum references."""

import math
import warnings
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.distance._src import nodedist
from toytree.utils import ToytreeError

MATRICES = [
    "get_node_distance_matrix",
    "get_tip_distance_matrix",
    "get_internal_node_distance_matrix",
]
ONE_NODE = [
    "get_descendant_dists",
    "iter_descendant_dists",
    "get_farthest_node",
    "get_farthest_node_distance",
]
TWO_NODES = ["get_node_distance", "get_node_path", "iter_node_path"]


def consume(result):
    """Materialize generator results so their validation runs."""
    return list(result) if hasattr(result, "__next__") else result


@pytest.fixture
def tree():
    """Return a small named tree with an explicit root stem."""
    return toytree.tree("((a:1,b:2)AB:3,c:4)R:9;")


@pytest.mark.parametrize("method", MATRICES + ONE_NODE + TWO_NODES)
def test_module_bound_and_invalid_tree(tree, method):
    """Keep module and bound calls identical and reject non-tree inputs."""
    args = (0, 1) if method in TWO_NODES else ()
    direct = consume(getattr(toytree.distance, method)(tree, *args))
    bound = consume(getattr(tree.distance, method)(*args))
    if method in MATRICES:
        np.testing.assert_array_equal(direct, bound)
    else:
        assert direct == bound
    with pytest.raises(ToytreeError, match="ToyTree"):
        consume(getattr(toytree.distance, method)(None, *args))


@pytest.mark.parametrize("method", ONE_NODE + TWO_NODES)
@pytest.mark.parametrize(
    "query", [True, np.bool_(False), 1.5, [], {}, 1000, "~[", "~a|b", "absent"]
)
def test_invalid_query(tree, method, query):
    """Reject Boolean, ambiguous, missing, and malformed endpoints."""
    args = (query, 0) if method in TWO_NODES else (query,)
    with pytest.raises(ToytreeError):
        consume(getattr(tree.distance, method)(*args))


@pytest.mark.parametrize("method", ONE_NODE + TWO_NODES)
def test_foreign_node_and_ambiguous_names(tree, method):
    """Do not guess node identity across trees or duplicate names."""
    args = (tree.copy()[0], 0) if method in TWO_NODES else (tree.copy()[0],)
    with pytest.raises(ToytreeError, match="belong"):
        consume(getattr(tree.distance, method)(*args))
    tree[1].name = "a"
    args = ("a", 0) if method in TWO_NODES else ("a",)
    with pytest.raises(ToytreeError, match="exactly one"):
        consume(getattr(tree.distance, method)(*args))


@pytest.mark.parametrize("method", MATRICES + ONE_NODE + ["get_node_distance"])
@pytest.mark.parametrize("bad", [0, 1, 0.5, "false", None])
def test_strict_topology_flag(tree, method, bad):
    """Reject truthy non-Boolean controls even for a self-distance."""
    args = (0, 0) if method == "get_node_distance" else ()
    with pytest.raises(TypeError, match="topology_only.*Boolean"):
        consume(getattr(tree.distance, method)(*args, topology_only=bad))


@pytest.mark.parametrize("method", MATRICES)
@pytest.mark.parametrize("bad", [0, 1, "no", None])
def test_strict_df_flag(tree, method, bad):
    """Reject non-Boolean DataFrame switches."""
    with pytest.raises(TypeError, match="df.*Boolean"):
        getattr(tree.distance, method)(df=bad)


@pytest.mark.parametrize("method", ONE_NODE[-2:])
@pytest.mark.parametrize("bad", [0, 1, "no", None])
def test_strict_descendants_flag(tree, method, bad):
    """Reject non-Boolean search-scope switches."""
    with pytest.raises(TypeError, match="descendants_only.*Boolean"):
        getattr(tree.distance, method)(descendants_only=bad)


def test_numpy_controls_and_numeric_names(tree):
    """Accept NumPy scalar controls without confusing numeric names."""
    tree[0].name = "1"
    assert tree.distance.get_node_distance("1", np.int64(0)) == 0.0
    assert tree.distance.get_node_distance(np.int32(1), "1", np.bool_(True)) == 2
    assert tree.distance.get_node_path(-1, "~^AB$") == (tree[-1], tree[-2])
    assert tree.distance.get_farthest_node() is tree.distance.get_farthest_node(None)
    assert (
        tree.distance.get_farthest_node_distance(descendants_only=np.bool_(True)) == 5.0
    )
    assert isinstance(
        tree.distance.get_node_distance_matrix(df=np.bool_(True)), pd.DataFrame
    )


@pytest.mark.parametrize("method", MATRICES)
def test_dataframe_labels(method):
    """Preserve legacy labels and provide unique integer labels explicitly."""
    tree = toytree.tree("(a:1,a:2,3:4);")
    nodes = (
        list(tree)
        if method == MATRICES[0]
        else (
            list(tree[: tree.ntips])
            if method == MATRICES[1]
            else list(tree[tree.ntips :])
        )
    )
    default = getattr(tree.distance, method)(df=True)
    assert list(default.index) == [n.name if n.is_leaf() else str(n.idx) for n in nodes]
    frame = getattr(tree.distance, method)(df=True, labels="idx")
    assert list(frame.index) == [n.idx for n in nodes]
    assert frame.index.is_unique and frame.index.dtype.kind == "i"
    pd.testing.assert_index_equal(frame.index, frame.columns)
    np.testing.assert_array_equal(frame.values, default.values)
    pd.testing.assert_frame_equal(
        frame, getattr(toytree.distance, method)(tree, df=True, labels="idx")
    )
    for bad in ("name", "IDX", False, ["idx"]):
        with pytest.raises(ToytreeError, match="labels"):
            getattr(tree.distance, method)(df=True, labels=bad)
    with pytest.raises(ToytreeError, match="df=True"):
        getattr(tree.distance, method)(labels="idx")


@pytest.mark.parametrize("bad", [-1.0, np.nan, np.inf, "1", True, 1j, None])
def test_relevant_edges_and_before_yield(tree, bad):
    """Validate only relevant edges and fail before yielding the root."""
    tree[1]._dist = bad
    assert tree.distance.get_node_distance(0, -1) == 4.0
    assert tree.distance.get_node_distance(1, 1) == 0.0
    assert tree.distance.get_node_path(0, 1) == (tree[0], tree[-2], tree[1])
    np.testing.assert_array_equal(
        tree.distance.get_internal_node_distance_matrix(), [[0, 3], [3, 0]]
    )
    assert list(tree.distance.iter_descendant_dists(0)) == [(tree[0], 0.0)]
    with pytest.raises(ToytreeError, match="finite, nonnegative"):
        next(tree.distance.iter_descendant_dists())
    with pytest.raises(ToytreeError):
        tree.distance.get_node_distance(0, 1)
    with pytest.raises(ToytreeError):
        tree.distance.get_tip_distance_matrix()
    assert np.isfinite(tree.distance.get_node_distance_matrix(topology_only=True)).all()


def test_tip_matrix_excludes_unary_trunk_and_root_stem():
    """Ignore every edge above the common ancestor of requested tips."""
    tree = toytree.tree("(((a:1,b:2)AB:3)U:4)R:5;")
    tree[-1]._dist = np.nan
    tree[-2]._dist = np.inf
    tree[-3]._dist = -1
    np.testing.assert_array_equal(
        tree.distance.get_tip_distance_matrix(), [[0, 3], [3, 0]]
    )
    with pytest.raises(ToytreeError):
        tree.distance.get_internal_node_distance_matrix()
    tree[-2]._dist = 4
    tree[-3]._dist = 3
    assert np.isfinite(tree.distance.get_node_distance_matrix()).all()
    assert tree.distance.get_farthest_node_distance() == 9


@pytest.mark.parametrize("newick", ["a:7;", "(a:1,b:2,c:3);"])
def test_empty_singleton_and_no_unrelated_validation(newick):
    """Validate arguments but no edge lengths for empty/self-only blocks."""
    tree = toytree.tree(newick)
    for node in tree:
        node._dist = np.nan
    internal = tree.distance.get_internal_node_distance_matrix(df=True, labels="idx")
    size = tree.nnodes - tree.ntips
    assert internal.shape == (size, size)
    assert internal.index.dtype.kind == "i"
    np.testing.assert_array_equal(internal.values, np.zeros((size, size)))
    if tree.ntips == 1:
        assert tree.distance.get_tip_distance_matrix().tolist() == [[0.0]]
        assert tree.distance.get_node_distance_matrix().tolist() == [[0.0]]
        assert tree.distance.get_farthest_node() is tree[0]
        assert list(tree.distance.iter_descendant_dists()) == [(tree[0], 0.0)]


def test_descendant_order_and_snapshot(tree):
    """Prepare distances on first iteration in stable preorder."""
    iterator = tree.distance.iter_descendant_dists(-2)
    first = next(iterator)
    tree[1]._dist = 10
    assert [first, *iterator] == [(tree[-2], 0.0), (tree[0], 1.0), (tree[1], 2.0)]
    assert tree.distance.get_descendant_dists(-2)[tree[1]] == 10


@pytest.mark.parametrize("method", MATRICES + ONE_NODE + ["get_node_distance"])
def test_overflow_without_warnings(method):
    """Reject unrepresentable finite sums before returning partial results."""
    tree = toytree.tree("((a:1,b:1)AB:1,c:1);")
    # Overflow appears on a root-to-tip path as well as in pair distances.
    tree[0]._dist = tree[-2]._dist = 1e308
    if method == "get_internal_node_distance_matrix":
        # Two nested internal edges, both included in this block.
        tree = toytree.tree("(((a:1,b:1)AB:1)U:1,c:1);")
        tree[-2]._dist = tree[-3]._dist = 1e308
    args = (0, -1) if method == "get_node_distance" else ()
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        with pytest.raises(ToytreeError, match="overflow.*rescale"):
            result = getattr(tree.distance, method)(*args)
            next(result) if method.startswith("iter_") else result


def graph_reference(tree, source):
    """Sum complete paths as exact rationals, independently of tree ancestors."""
    adjacency = {n.idx: [] for n in tree}
    for node in tree[:-1]:
        edge = Fraction(float(node.dist))
        adjacency[node.idx].append((node.up.idx, edge))
        adjacency[node.up.idx].append((node.idx, edge))
    result = {source: Fraction(0)}
    stack = [source]
    while stack:
        index = stack.pop()
        for other, edge in adjacency[index]:
            if other not in result:
                result[other] = result[index] + edge
                stack.append(other)
    return result


@pytest.mark.parametrize(
    "lengths",
    [
        [1e300, 1e-300, 1e299, 1e280, 0, 1e300],
        [np.nextafter(0.0, 1.0), 1e-323, 0, 5e-324, 0, 5e-324],
        [1.0, np.nextafter(1.0, 2.0), 2.0, np.nextafter(2.0, 3.0), 0.0, 3.0],
        [1e16, 1.0, 1.0, 1.0, 1.0, 1.0],
    ],
)
def test_exact_arithmetic_reference(lengths):
    """Compare scalar, matrix, and traversal results to exact graph sums."""
    tree = toytree.tree("((((a:1)A:1)B:1)C:1,(b:1)D:1)R:9;")
    for node, length in zip(tree[:-1], lengths):
        node._dist = float(length)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        matrix = tree.distance.get_node_distance_matrix()
        assert np.array_equal(matrix, matrix.T)
        assert np.all(np.diag(matrix) == 0)
        assert np.isfinite(matrix).all()
        for source in tree:
            reference = graph_reference(tree, source.idx)
            for dest in tree:
                expected = float(reference[dest.idx])
                assert tree.distance.get_node_distance(source, dest) == expected
                assert math.isclose(
                    matrix[source.idx, dest.idx], expected, rel_tol=2e-15, abs_tol=0
                )
            farthest = float(max(reference.values()))
            assert math.isclose(
                tree.distance.get_farthest_node_distance(source),
                farthest,
                rel_tol=2e-15,
            )
            for desc, value in tree.distance.iter_descendant_dists(source):
                assert math.isclose(
                    value, float(reference[desc.idx]), rel_tol=2e-15, abs_tol=0
                )
        for method, indices in [
            (MATRICES[1], list(range(tree.ntips))),
            (MATRICES[2], list(range(tree.ntips, tree.nnodes))),
        ]:
            np.testing.assert_allclose(
                getattr(tree.distance, method)(),
                matrix[np.ix_(indices, indices)],
                rtol=2e-15,
                atol=0,
            )


def test_subset_matrices_do_not_allocate_all_node_matrix(monkeypatch):
    """Allocate only the requested block on a tree dominated by unary nodes."""
    tree = toytree.tree("(" * 30 + "(a:1,b:2)" + ":1)" * 30 + ";")
    original = nodedist.np.zeros
    seen = []

    def zeros(shape, *args, **kwargs):
        if isinstance(shape, tuple) and len(shape) == 2:
            seen.append(shape)
        return original(shape, *args, **kwargs)

    monkeypatch.setattr(nodedist.np, "zeros", zeros)
    tree.distance.get_tip_distance_matrix()
    assert seen == [(2, 2)]


def test_metadata_and_identity_unchanged(tree):
    """Preserve typed features and node identity through every public call."""
    tree = tree.set_node_data(
        "group",
        {0: "one", 2: "two"},
        metadata={"type": "categorical", "state_labels": ["two", "one"]},
    )
    tree[0].payload = (None, 2**60 + 1, {"a": [1.0, -0.0]})
    snapshot = [(n, n.up, n.children, n.idx, n.height, n.dist, n.name) for n in tree]
    before = tree.write(features=["group", "payload"], include_metadata=True)
    for method in MATRICES + ONE_NODE + TWO_NODES:
        args = (0, 1) if method in TWO_NODES else ()
        consume(getattr(tree.distance, method)(*args))
    assert snapshot == [
        (n, n.up, n.children, n.idx, n.height, n.dist, n.name) for n in tree
    ]
    assert tree.write(features=["group", "payload"], include_metadata=True) == before
    restored = toytree.tree(before)
    np.testing.assert_array_equal(
        restored.distance.get_node_distance_matrix(),
        tree.distance.get_node_distance_matrix(),
    )
    assert restored.feature_metadata["group"] == tree.feature_metadata["group"]


def test_seeded_exact_reference_corpus():
    """Check varied finite exponents against complete rational path sums."""
    rng = np.random.default_rng(901)
    for _ in range(20):
        tree = toytree.rtree.unittree(8, seed=123)
        lengths = np.ldexp(
            rng.uniform(0.5, 1.0, tree.nnodes - 1),
            rng.integers(-1070, 1000, tree.nnodes - 1),
        )
        for node, length in zip(tree[:-1], lengths):
            node._dist = float(length)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            matrix = tree.distance.get_node_distance_matrix()
            for node in tree:
                ref = graph_reference(tree, node.idx)
                for other in tree:
                    expected = float(ref[other.idx])
                    assert tree.distance.get_node_distance(node, other) == expected
                    assert math.isclose(
                        matrix[node.idx, other.idx], expected, rel_tol=3e-15, abs_tol=0
                    )


def test_failed_calls_leave_every_attribute_unchanged(tree):
    """Failure does not edit topology, data, caches, or scientific metadata."""
    tree = tree.set_node_data("group", {0: "a"}, metadata={"type": "categorical"})
    tree[1]._dist = -1.0
    before = [dict(vars(n)) for n in tree]
    metadata = tree.feature_metadata
    for method in MATRICES[:2] + ONE_NODE + ["get_node_distance"]:
        args = (0, 1) if method == "get_node_distance" else ()
        with pytest.raises(ToytreeError):
            consume(getattr(tree.distance, method)(*args))
        assert before == [vars(n) for n in tree]
        assert tree.feature_metadata == metadata


def test_farthest_avoids_matrix_and_preserves_zero_ties(monkeypatch):
    """A linear search includes internal nodes and uses minimum-index ties."""
    tree = toytree.tree("((a:0,b:0):0,c:0):9;")

    def forbidden(*args, **kwargs):
        raise AssertionError("farthest search allocated a matrix")

    monkeypatch.setattr(nodedist, "_distance_matrix", forbidden)
    for desc in (False, True):
        assert tree.distance.get_farthest_node(descendants_only=desc) is tree[0]
        assert tree.distance.get_farthest_node_distance(descendants_only=desc) == 0.0
    assert tree.distance.get_farthest_node(2, descendants_only=True) is tree[2]
