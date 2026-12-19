"""Checked refresh, selection and pruning compatibility."""

from itertools import product

import numpy as np
import pytest

import toytree
from toytree.mod._src.mod_topo import prune
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
from validation.tree_update.pruning_contract import ordered_prune

baseline = load_snapshot("validation.tree_update.reference").baseline
functions = load_snapshot("validation.tree_update.reference").functions


def snapshot(tree):
    """Read structural state without relying on Newick serialization."""
    return [
        (
            n.name,
            n.idx,
            n.dist,
            n.height,
            n._x,
            n.up.idx if n.up is not None else None,
            tuple(c.idx for c in n.children),
        )
        for n in tree
    ]


@pytest.mark.parametrize("shape", ["baltree", "unittree", "imbtree"])
@pytest.mark.parametrize("size", [1, 100, 10000])
def test_update_matches_reference(shape, size):
    """Preserve the complete index and coordinate convention on deep trees."""
    tree = toytree.tree("a;") if size == 1 else getattr(toytree.rtree, shape)(size)
    for n in tree:
        n._dist = (n.idx % 9 - 3) / 10
    tree[-1]._dist = 4
    functions()["update"](tree)
    expected = snapshot(tree)
    tree._update()
    assert snapshot(tree) == expected


@pytest.mark.parametrize("malformation", ["parent", "cycle", "root", "type"])
def test_invalid_update_preserves_caches(malformation):
    """Reject malformed graphs before changing any cached node state."""
    tree = toytree.tree("((a,b),c);")
    nodes = list(tree)
    before = [(n._idx, n._height, n._x) for n in nodes]
    cache = dict(tree._idx_dict)
    counts = tree.ntips, tree.nnodes
    if malformation == "parent":
        tree[0]._up = tree[-1]
    elif malformation == "cycle":
        tree[0]._children = (tree[-2],)
        tree[-2]._up = tree[0]
    elif malformation == "root":
        tree[-1]._up = tree[0]
    else:
        tree[-1]._children += (object(),)
    error = AttributeError if malformation == "type" else ToytreeError
    with pytest.raises(error):
        tree._update()
    assert before == [(n._idx, n._height, n._x) for n in nodes]
    assert cache == tree._idx_dict
    assert counts == (tree.ntips, tree.nnodes)


@pytest.mark.parametrize("flags", list(product([False, True], repeat=4)))
@pytest.mark.parametrize(
    "selection", [(), ("a",), ("a", "c"), ("AB", "a"), ("~[ac]$",), ("a", "a", 2)]
)
def test_prune_matches_reference(flags, selection):
    """Match the ordered contract exactly across all prune options."""
    tree = toytree.tree("((((a:1,b:2)AB:3)U:2,c:4,d:2)X:1,e:5)R;")
    tree[-1]._dist = 7
    preserve, require, stem, inplace = flags
    kwargs = dict(
        preserve_dists=preserve,
        require_root=require,
        include_stem=stem,
        inplace=inplace,
    )
    original = snapshot(tree)
    expected = ordered_prune(
        tree,
        *selection,
        preserve_dists=preserve,
        require_root=require,
        include_stem=stem,
    )
    functions()["update"](expected)
    result = prune(tree, *selection, **kwargs)
    assert snapshot(result) == snapshot(expected)
    if not inplace:
        assert snapshot(tree) == original
    else:
        assert result is tree


@pytest.mark.parametrize("shape", ["baltree", "imbtree"])
def test_prune_distances_and_owned_nodes(shape):
    """Independently check paths, ownership and current tree structure."""
    tree = getattr(toytree.rtree, shape)(100)
    selected = list(tree)[: tree.ntips : 3]
    names = [n.name for n in selected]
    distances = tree.distance.get_tip_distance_matrix(df=True).loc[names, names]
    original_nodes = list(tree)
    original = snapshot(tree)
    root = tree.treenode
    result = prune(tree, *selected, inplace=True)
    assert result is tree
    assert result.treenode is not root
    assert not {id(n) for n in original_nodes} & {id(n) for n in result}
    # Atomic publication replaces the graph; old references remain intact.
    assert snapshot(original_nodes) == original
    assert result.get_tip_labels() == names
    for node in result:
        assert result[node.idx] is node
        assert result.get_nodes(node) == [node]
    for old in selected:
        with pytest.raises(ValueError, match="belongs to a different tree"):
            result.get_nodes(old)
    observed = result.distance.get_tip_distance_matrix(df=True).loc[names, names]
    np.testing.assert_allclose(observed, distances)
    assert all(child.up is node for node in result for child in node.children)


def test_selection_and_bad_queries():
    """Retain duplicate-name, mixed-selector and failed-query behavior."""
    tree = toytree.tree("((a,a)AB,b)R;")
    assert len(tree.get_nodes("a")) == 2
    assert {n.name for n in tree.get_nodes("~[ab]$", 3, tree[-1])} == {
        "a",
        "b",
        "AB",
        "R",
    }
    node = tree[0]
    node._idx = -999
    assert tree.get_nodes(node) == [node]
    tree._update()
    before = snapshot(tree)
    for query in [("missing",), (toytree.Node("a"),), ("~[",)]:
        with pytest.raises((ValueError, ToytreeError)):
            prune(tree, *query, inplace=True)
        assert snapshot(tree) == before


@pytest.mark.parametrize(
    "operation, expected", [("reroot", 2), ("unrooted", 1), ("same", 1)]
)
def test_root_refresh_counts(monkeypatch, operation, expected):
    """Only the intermediate unroot and final root refresh remain."""
    tree = toytree.tree("((a,b),(c,d));")
    if operation == "unrooted":
        tree.unroot(inplace=True)
    original = toytree.ToyTree._update
    calls = []

    def measured(self):
        calls.append(1)
        return original(self)

    monkeypatch.setattr(toytree.ToyTree, "_update", measured)
    if operation == "same":
        tree.root("a", "b", root_dist=0, inplace=True)
    else:
        tree.root("a", inplace=True)
    assert len(calls) == expected


@pytest.mark.parametrize("length", [0.0, float("inf"), float("-inf"), float("nan")])
def test_update_keeps_length_policy(length):
    """Structural checking does not introduce a new branch-length policy."""
    tree = toytree.tree("(a,b);")
    tree[0]._dist = length
    functions()["update"](tree)
    expected = [(n._height, n._x, n._idx) for n in tree]
    tree._update()
    np.testing.assert_equal([(n._height, n._x, n._idx) for n in tree], expected)


def test_prune_wide_polytomy():
    """Retain exact child ordering when pruning a wide multifurcation."""
    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(200)) + ");")
    queries = tree.get_tip_labels()[::3]
    expected = ordered_prune(tree, *queries)
    functions()["update"](expected)
    result = prune(tree, *queries)
    assert snapshot(result) == snapshot(expected)


@pytest.mark.parametrize("seed", range(8))
def test_random_prune_differential(seed):
    """Compare arbitrary mixtures of internal and tip selections."""
    tree = toytree.rtree.unittree(25, seed=seed)
    rng = np.random.default_rng(seed)
    query = [int(i) for i in rng.choice(tree.nnodes, size=8, replace=False)]
    flags = dict(
        preserve_dists=bool(seed & 1),
        require_root=bool(seed & 2),
        include_stem=bool(seed & 4),
    )
    expected = ordered_prune(tree, *query, **flags)
    functions()["update"](expected)
    result = prune(tree, *query, **flags)
    assert snapshot(result) == snapshot(expected)


@pytest.mark.parametrize("flags", list(product([False, True], repeat=3)))
def test_ordered_reference_against_explicit_tree(flags, monkeypatch):
    """Pin the oracle to hand-derived topology, order, path sums, and stems."""
    from toytree.mod._src import mod_topo

    tree = toytree.tree(
        "((((a:1,b:2)AB:3)U:2,c:4,d:2)X:1,e:5)R:7;",
        internal_labels="name",
    )
    preserve, require, stem = flags
    length = 6 if preserve else 1
    text = (
        f"((a:{length},c:4)X:1)R:{7 if stem else 0};"
        if require
        else f"(a:{length},c:4)X:{1 if stem else 0};"
    )
    expected = toytree.tree(text, internal_labels="name")

    def forbidden(*args, **kwargs):
        raise AssertionError("oracle must not use production pruning/deletion")

    monkeypatch.setattr(mod_topo, "_prune_selected", forbidden)
    monkeypatch.setattr(toytree.Node, "_delete", forbidden)
    observed = ordered_prune(
        tree,
        "a",
        "c",
        preserve_dists=preserve,
        require_root=require,
        include_stem=stem,
    )
    assert snapshot(observed) == snapshot(expected)


def test_historical_order_is_not_the_current_contract():
    """Keep the historical benchmark frozen without reinstating its order bug."""
    tree = toytree.tree("(((a:1,b:2)AB:3,c:4)X:1,d:5)R:7;", internal_labels="name")
    with baseline() as refs:
        historical = refs["prune"](tree, "a", "c")
    assert historical.get_tip_labels() == ["c", "a"]
    assert ordered_prune(tree, "a", "c").get_tip_labels() == ["a", "c"]
    assert prune(tree, "a", "c").get_tip_labels() == ["a", "c"]


@pytest.mark.parametrize(
    "text",
    [
        "a:7;",
        "(((:1,a:2)U:3,a:4)A:5,b:6)R:7;",
        "(((a:1)U:2)A:3)R:4;",
        "(a:1,b:2,c:3,d:4)R:5;",
    ],
)
def test_all_node_subsets_match_ordered_reference(text):
    """Check every tip/internal subset, including duplicate and empty names."""
    from itertools import combinations

    tree = toytree.tree(text, internal_labels="name")
    original = snapshot(tree)
    for size in range(1, tree.nnodes + 1):
        for query in combinations(range(tree.nnodes), size):
            for preserve, require, stem in product([False, True], repeat=3):
                options = dict(
                    preserve_dists=preserve, require_root=require, include_stem=stem
                )
                expected = ordered_prune(tree, *query, **options)
                functions()["update"](expected)
                assert snapshot(prune(tree, *query, **options)) == snapshot(expected)
    assert snapshot(tree) == original
