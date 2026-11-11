"""Collapse selection, order, distances, metadata, and atomic-edit regressions."""

import math

import numpy as np
import pytest

import toytree
def portable_newick(tree):
    """Serialize metadata through the public writer for structural checks."""
    return tree.write(features=set(tree.features) - {'idx', 'height'}, include_metadata=True) + '\n'

from toytree.utils import ToytreeError


def tree_fixture():
    """Create nested clades with distinct lengths and a nonzero root stem."""
    return toytree.tree(
        "(((a:1,b:2)AB:3,c:4)ABC:5,(d:6,e:7)DE:8)R:9;", internal_labels="name"
    )


def depths(tree):
    """Measure each ordered tip path, including the preserved root stem."""
    return [
        sum(n.dist for n in tip.iter_ancestors()) + tip.dist
        for tip in tree[: tree.ntips]
    ]


def test_nested_order_distances_stem_and_original():
    """Collapse nested clades without reordering tips or modifying the input."""
    tree = tree_fixture()
    original = portable_newick(tree)
    result = tree.mod.collapse_nodes("AB", "ABC", min_dist=None, min_support=None)
    assert result.get_tip_labels() == tree.get_tip_labels() == list("abcde")
    assert depths(result) == depths(tree)
    assert [n.dist for n in result[:3]] == [9, 10, 9]
    assert result.treenode.dist == 9
    assert [n.name for n in result.treenode.children] == ["a", "b", "c", "DE"]
    assert portable_newick(tree) == original
    # Pairwise distances deliberately gain twice the removed shared path.
    assert result.distance.get_node_distance("a", "b") == 19
    assert tree.distance.get_node_distance("a", "b") == 3


def test_union_strict_thresholds_and_original_lengths():
    """Combine independent strict criteria against the original tree."""
    tree = tree_fixture().set_node_data("support", {"AB": 40, "ABC": 70, "DE": 90})
    result = tree.mod.collapse_nodes("DE", min_dist=5, min_support=70)
    assert {n.name for n in result[result.ntips :]} == {"ABC", "R"}
    result = tree.mod.collapse_nodes(min_dist=None, min_support=70)
    assert {n.name for n in result[result.ntips :]} == {"ABC", "DE", "R"}
    # Both initially short edges must collapse even if a descendant collapse
    # changes the next edge's children and lengths.
    result = tree.mod.collapse_nodes(min_dist=6, min_support=None)
    assert {n.name for n in result[result.ntips :]} == {"DE", "R"}


def test_python_defaults_and_disabled_criteria():
    """Retain Python numeric defaults while allowing independent disabling."""
    tree = toytree.tree("((a,b)A:0,(c,d)B:1)R;", internal_labels="name")
    assert tree.mod.collapse_nodes().nnodes == tree.nnodes - 1
    assert (
        tree.mod.collapse_nodes(min_dist=None, min_support=None).nnodes == tree.nnodes
    )
    assert (
        tree.mod.collapse_nodes("B", min_dist=None, min_support=None).nnodes
        == tree.nnodes - 1
    )
    assert tree.mod.collapse_nodes(min_dist=None, min_support=70).nnodes == tree.nnodes


@pytest.mark.parametrize(
    "text", ["a:3;", "(a,b,c)R:2;", "((a,b)A:2)R:3;", "(((a,b)A:2)U:3,c)R:4;"]
)
def test_small_multifurcating_and_unary_trees(text):
    """Handle minimal trees, multifurcations, and unary ancestors."""
    tree = toytree.tree(text, internal_labels="name")
    result = (
        tree.mod.collapse_nodes("A", min_dist=None, min_support=None)
        if "A" in text
        else tree.mod.collapse_nodes(min_dist=100, min_support=100)
    )
    assert result.get_tip_labels() == tree.get_tip_labels()
    assert depths(result) == depths(tree)
    assert result.treenode.dist == tree.treenode.dist
    if "U" in text:
        assert len(result.get_nodes("U")[0].children) == 2
        # Retain a genuinely unary unselected node too.
        result = tree.mod.collapse_nodes(min_dist=None, min_support=None)
        assert len(result.get_nodes("U")[0].children) == 1


@pytest.mark.parametrize(
    "support", [None, float("nan"), pytest.param("pd.NA", id="pandas-missing")]
)
def test_missing_support(support):
    """Missing support skips filtering but remains explicitly selectable."""
    if support == "pd.NA":
        import pandas as pd

        support = pd.NA
    tree = tree_fixture()
    tree.get_nodes("AB")[0]._support = support
    assert tree.mod.collapse_nodes(min_dist=None, min_support=100).nnodes == tree.nnodes
    assert (
        tree.mod.collapse_nodes("AB", min_dist=None, min_support=100).nnodes
        == tree.nnodes - 1
    )


@pytest.mark.parametrize("value", [float("inf"), -float("inf"), "bad", [0.5], True])
def test_invalid_support_is_checked_only_when_requested(value):
    """Invalid support matters only when the support criterion is enabled."""
    tree = tree_fixture()
    tree.get_nodes("AB")[0]._support = value
    assert (
        tree.mod.collapse_nodes(min_dist=None, min_support=None).nnodes == tree.nnodes
    )
    with pytest.raises(ToytreeError, match="support"):
        tree.mod.collapse_nodes(min_dist=None, min_support=0, inplace=True)
    assert tree.nnodes == 9


@pytest.mark.parametrize(
    "kwargs",
    [
        {"min_dist": -1},
        {"min_dist": math.inf},
        {"min_support": math.nan},
        {"min_support": True},
    ],
)
def test_invalid_thresholds(kwargs):
    """Reject invalid thresholds before editing."""
    with pytest.raises(ToytreeError):
        tree_fixture().mod.collapse_nodes(**kwargs)


@pytest.mark.parametrize("invalid", [-1, math.nan, math.inf])
def test_invalid_lengths_do_not_mutate_inplace(invalid):
    """Invalid lengths leave the original node graph intact."""
    tree = tree_fixture()
    tree[0]._dist = invalid
    nodes = list(tree)
    children = [n.children for n in tree]
    with pytest.raises(ToytreeError, match="branch lengths"):
        tree.mod.collapse_nodes("AB", min_dist=None, min_support=None, inplace=True)
    assert list(tree) == nodes
    assert [n.children for n in tree] == children


def test_late_overflow_rolls_back_inplace():
    """Roll back earlier successful collapses if a later sum overflows."""
    tree = tree_fixture()
    tree.get_nodes("DE")[0]._dist = np.finfo(float).max
    tree.get_nodes("d")[0]._dist = np.finfo(float).max
    nodes = list(tree)
    children = [n.children for n in tree]
    with pytest.raises(ToytreeError, match="overflow"):
        tree.mod.collapse_nodes(
            "AB", "DE", min_dist=None, min_support=None, inplace=True
        )
    assert list(tree) == nodes
    assert [n.children for n in tree] == children


def test_inplace_node_query_commit():
    """Remap Node selectors and retain the ToyTree identity on commit."""
    tree = tree_fixture()
    result = tree.mod.collapse_nodes(
        tree.get_nodes("AB")[0], min_dist=None, min_support=None, inplace=True
    )
    assert result is tree
    assert tree.nnodes == 8
    assert tree.get_tip_labels() == list("abcde")


def test_sparse_typed_features_ownership_and_repeated_roundtrips():
    """Preserve surviving typed data and remove orphaned feature metadata."""
    tree = tree_fixture()
    ab = tree.get_nodes("AB")[0]
    ab.lost = "discard"
    tree[0].kept = {"large": 2**70, "nested": (None, -0.0, ["001", True])}
    tree.treenode.kept = "root data"
    tree = tree.set_node_data(
        "lost", metadata={"association": "edge", "notes": {"source": "removed"}}
    )
    tree = tree.set_node_data("kept", metadata={"association": "edge"})
    tree = tree.set_node_data(
        "habitat",
        default="wet",
        metadata={"type": "categorical", "state_labels": ("dry", "wet")},
    )
    tree = tree.set_node_data(
        "posterior",
        default=(0.25, 0.75),
        metadata={"type": "probabilities", "state_labels": (1, 0)},
    )
    tree = tree.set_node_data("support", {"AB": 20, "DE": 90})
    result = tree.mod.collapse_nodes("AB", min_dist=None, min_support=None)
    assert "lost" not in result.features
    assert "lost" not in result.feature_metadata
    assert "lost" not in result.edge_features
    assert result.get_nodes("DE")[0].support == 90
    assert math.isnan(result[0].support)
    assert not hasattr(result[1], "kept")
    assert result[0].kept == tree[0].kept
    assert result.treenode.kept == "root data"
    assert result.feature_metadata == {
        k: v for k, v in tree.feature_metadata.items() if k != "lost"
    }
    serialized = portable_newick(result)
    for _ in range(3):
        result = toytree.tree(serialized)
        assert not hasattr(result[1], "kept")
        assert math.copysign(1, result[0].kept["nested"][1]) == -1
        assert type(result[0].kept["large"]) is int
        assert result[0].posterior == (0.25, 0.75)
        assert portable_newick(result) == serialized


def test_unselected_unary_child_remains_after_collapse():
    """Do not simplify unselected unary descendants."""
    tree = toytree.tree("(((a:1)U:2,b:3)A:4,c:5)R:6;", internal_labels="name")
    result = tree.mod.collapse_nodes("A", min_dist=None, min_support=None)
    assert len(result.get_nodes("U")[0].children) == 1
    assert result.get_nodes("U")[0].dist == 6
    assert depths(result) == depths(tree)
    assert result.get_tip_labels() == list("abc")


def test_thresholds_ignore_tip_and_root_support():
    """Support validation and filtering consider only eligible internal nodes."""
    tree = tree_fixture()
    tree[0]._support = "not internal"
    tree.treenode._support = float("inf")
    result = tree.mod.collapse_nodes(min_support=70, min_dist=None)
    assert result.nnodes == tree.nnodes


def test_retained_metadata_only_declarations_are_not_dropped():
    """An explicitly stored null retains its feature metadata and sparse presence."""
    tree = tree_fixture()
    tree.get_nodes("AB")[0].tag = "removed"
    tree[0].tag = None
    tree = tree.set_node_data("tag", metadata={"notes": {"source": "retained null"}})
    result = tree.mod.collapse_nodes("AB", min_dist=None, min_support=None)
    assert result[0].tag is None
    assert "tag" in result.feature_metadata
    assert not hasattr(result[1], "tag")
