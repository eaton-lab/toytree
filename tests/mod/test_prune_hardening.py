# ruff: noqa: D103
"""Ordered pruning, explicit node semantics, portable data, and atomic failure."""

import itertools
import math

import numpy as np
import pytest

import toytree
def portable_newick(tree):
    """Serialize metadata through the public writer for structural checks."""
    return tree.write(features=set(tree.features) - {'idx', 'height'}, include_metadata=True) + '\n'

from toytree.utils import ToytreeError


def tree_fixture():
    return toytree.tree(
        "(((a:1,b:2)AB:3,c:4)ABC:5,(d:6,e:7)DE:8)R:9;", internal_labels="name"
    )


def distance(tree, a, b):
    return tree.distance.get_node_distance(a, b)


def test_order_and_distances_for_all_nonempty_tip_subsets():
    tree = tree_fixture()
    original = portable_newick(tree)
    for size in range(1, tree.ntips + 1):
        for keep in itertools.combinations(tree.get_tip_labels(), size):
            result = tree.mod.prune(*keep)
            assert result.get_tip_labels() == list(keep)
            assert result.treenode.name == tree.get_mrca_node(*keep).name
            for a, b in itertools.combinations(keep, 2):
                assert distance(result, a, b) == distance(tree, a, b)
            removed = set(tree.get_tip_labels()) - set(keep)
            if removed:
                result = tree.mod.drop_tips(*removed)
                assert result.get_tip_labels() == list(keep)
                assert result.treenode.name == "R"
                assert result.treenode.dist == 9
                for name in keep:
                    assert distance(result, "R", name) == distance(tree, "R", name)
    assert portable_newick(tree) == original


def test_explicit_internal_nodes_are_individual_not_clades():
    tree = tree_fixture()
    selected = tree.mod.prune("AB")
    assert selected.nnodes == selected.ntips == 1
    assert selected.treenode.name == "AB"
    selected = tree.mod.prune("a", "AB", "d")
    assert selected.get_tip_labels() == ["a", "d"]
    assert len(selected.get_nodes("AB")[0].children) == 1
    extracted = tree.mod.extract_subtree("a", "c")
    assert extracted.get_tip_labels() == ["a", "b", "c"]
    assert extracted.treenode.name == "ABC"
    assert tree.mod.prune("R").nnodes == 1


@pytest.mark.parametrize("require", [False, True])
@pytest.mark.parametrize("include", [False, True])
@pytest.mark.parametrize("preserve", [False, True])
def test_nested_path_root_and_stem_controls(require, include, preserve):
    tree = tree_fixture()
    result = tree.mod.prune(
        "a", "c", require_root=require, include_stem=include, preserve_dists=preserve
    )
    assert result.treenode.name == ("R" if require else "ABC")
    assert result.treenode.dist == ((9 if require else 5) if include else 0)
    assert result.get_nodes("a")[0].dist == (4 if preserve else 1)
    assert result.get_nodes("c")[0].dist == 4
    assert result.get_tip_labels() == ["a", "c"]


def test_unary_handling_and_drop_compatibility(capsys):
    tree = toytree.tree("(((a:1)U:2,b:3)A:4,(c:1,d:1)B:2)R:6;", internal_labels="name")
    dropped = tree.mod.drop_tips("c", "d")
    assert len(dropped.get_nodes("U")[0].children) == 1
    assert dropped.treenode.name == "R" and dropped.treenode.dist == 6
    assert not capsys.readouterr().err
    pruned = tree.mod.prune("a", "b")
    assert "U" not in [n.name for n in pruned]
    assert pruned.get_nodes("a")[0].dist == 3
    ignored = tree.mod.drop_tips("A")
    assert portable_newick(ignored) == portable_newick(tree)
    assert (
        capsys.readouterr().err
        == "Only tip Nodes are removed. See `mod.remove_nodes`.\n"
    )


@pytest.mark.parametrize("text", ["a:7;", "(a:1,b:2,c:3)R:4;", "(((a:1)U:2)A:3)R:4;"])
def test_single_tip_star_and_unary_tree(text):
    tree = toytree.tree(text, internal_labels="name")
    all_nodes = tree.mod.prune(include_stem=True)
    assert portable_newick(all_nodes) == portable_newick(tree)
    result = tree.mod.prune("a", include_stem=True)
    assert result.nnodes == 1
    assert result.treenode.dist == (1 if tree.nnodes > 1 else 7)
    extracted = tree.mod.extract_subtree(tree.treenode, include_stem=True)
    assert portable_newick(extracted) == portable_newick(tree)


@pytest.mark.parametrize(
    "method,query",
    [
        ("prune", ("a", "c")),
        ("drop_tips", ("b", "d", "e")),
        ("extract_subtree", ("a", "c")),
    ],
)
def test_sparse_metadata_survives_and_orphaned_declarations_are_removed(method, query):
    tree = tree_fixture()
    tree.get_nodes("DE")[0].lost = "only removed"
    tree[0].data = {"int": 2**70, "value": (None, -0.0, "001")}
    tree[1].data = None
    tree = tree.set_node_data("lost", metadata={"association": "edge"})
    tree = tree.set_node_data(
        "data", metadata={"association": "edge", "notes": {"source": "test"}}
    )
    tree = tree.set_node_data(
        "habitat",
        default="wet",
        metadata={"type": "categorical", "state_labels": ("dry", "wet")},
    )
    tree = tree.set_node_data(
        "p",
        default=(0.75, 0.25),
        metadata={"type": "probabilities", "state_labels": (1, 0)},
    )
    tree = tree.set_node_data("support", {"AB": 90, "ABC": 70})
    tree.get_nodes("ABC")[0].rootdata = "preserved"
    result = getattr(tree.mod, method)(*query)
    assert "lost" not in result.features and "lost" not in result.feature_metadata
    assert "lost" not in result.edge_features
    assert result.feature_metadata == {
        k: v for k, v in tree.feature_metadata.items() if k != "lost"
    }
    assert not hasattr(result.get_nodes("c")[0], "data")
    assert result.get_nodes("ABC")[0].support == 70
    assert result.get_nodes("ABC")[0].rootdata == "preserved"
    assert math.isnan(result.get_nodes("a")[0].support)
    serialized = portable_newick(result)
    for _ in range(3):
        result = toytree.tree(serialized)
        a = result.get_nodes("a")[0]
        assert type(a.data["int"]) is int and a.data["int"] == 2**70
        assert isinstance(a.data["value"], tuple)
        assert math.copysign(1, a.data["value"][1]) == -1
        assert a.p == (0.75, 0.25)
        assert not hasattr(result.get_nodes("c")[0], "data")
        assert portable_newick(result) == serialized


@pytest.mark.parametrize(
    "method,query",
    [("prune", ("a", "d")), ("drop_tips", ("b",)), ("extract_subtree", ("a",))],
)
@pytest.mark.parametrize("invalid", [-1, math.nan, math.inf])
def test_invalid_lengths_leave_input_graph_unchanged(method, query, invalid):
    tree = tree_fixture()
    tree.get_nodes("e")[0]._dist = invalid
    nodes, children = list(tree), [n.children for n in tree]
    kwargs = {} if method == "extract_subtree" else {"inplace": True}
    with pytest.raises(ToytreeError, match="branch lengths"):
        getattr(tree.mod, method)(*query, **kwargs)
    assert all(a is b for a, b in zip(tree, nodes))
    assert [n.children for n in tree] == children


@pytest.mark.parametrize(
    "method,query", [("prune", ("a", "d")), ("drop_tips", ("b", "c", "e"))]
)
def test_overflow_after_earlier_suppression_is_atomic(method, query):
    tree = tree_fixture()
    tree.get_nodes("d")[0]._dist = np.finfo(float).max
    tree.get_nodes("DE")[0]._dist = np.finfo(float).max
    nodes, children = list(tree), [n.children for n in tree]
    with pytest.raises(ToytreeError, match="overflow"):
        getattr(tree.mod, method)(*query, inplace=True)
    assert all(a is b for a, b in zip(tree, nodes))
    assert [n.children for n in tree] == children


@pytest.mark.parametrize("name", ["preserve_dists", "require_root", "include_stem"])
def test_boolean_controls_validate_before_mutation(name):
    tree = tree_fixture()
    before = portable_newick(tree)
    with pytest.raises(ToytreeError, match="Boolean"):
        tree.mod.prune("a", inplace=True, **{name: "false"})
    assert portable_newick(tree) == before


@pytest.mark.parametrize("method", ["prune", "drop_tips"])
def test_inplace_node_selectors_commit_to_original_tree(method):
    tree = tree_fixture()
    result = getattr(tree.mod, method)(tree.get_nodes("b")[0], inplace=True)
    assert result is tree
    assert result.get_tip_labels() == (
        ["b"] if method == "prune" else ["a", "c", "d", "e"]
    )
