"""Stem retention is independent of subtree selection and distance preservation."""

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError


def _tree():
    tree = toytree.tree("((((a:1,b:2)AB:3,c:4)ABC:5,d:6)ABCD:7,e:8)R;")
    tree.treenode._dist = 9
    tree.set_node_data("trait", default={"values": [1, 2]}, inplace=True)
    return tree


def _snapshot(tree):
    return [(n.name, n.dist, n.height, n.idx, n.up) for n in tree]


@pytest.mark.parametrize("method", ["prune", "extract_subtree"])
@pytest.mark.parametrize("query", [("a",), ("a", "b"), ("AB",), ("R",)])
@pytest.mark.parametrize("include", [False, True])
def test_selected_root_stem(method, query, include):
    """Retain only the chosen root's original incoming length when requested."""
    tree = _tree()
    before = _snapshot(tree)
    expected = tree.get_mrca_node(*query)
    result = getattr(tree.mod, method)(*query, include_stem=include)
    assert result.treenode.name == expected.name
    assert result.treenode.dist == (expected.dist if include else 0)
    assert _snapshot(tree) == before
    assert all(n not in tree for n in result)


@pytest.mark.parametrize("method", ["prune", "extract_subtree"])
def test_default_and_module_interface(method):
    """The omitted option clears the root distance through both interfaces."""
    tree = _tree()
    bound = getattr(tree.mod, method)("a", "b")
    module = getattr(toytree.mod, method)(tree, "a", "b")
    assert bound.treenode.dist == module.treenode.dist == 0
    np.testing.assert_allclose(
        bound.distance.get_tip_distance_matrix(), [[0, 3], [3, 0]]
    )


@pytest.mark.parametrize("include", [False, True])
@pytest.mark.parametrize("require", [False, True])
@pytest.mark.parametrize("inplace", [False, True])
@pytest.mark.parametrize("preserve", [False, True])
def test_prune_independent_controls(include, require, inplace, preserve):
    """Root identity, its stem, and retained path lengths are separate controls."""
    tree = _tree()
    before = _snapshot(tree)
    result = tree.mod.prune(
        "a",
        "c",
        require_root=require,
        preserve_dists=preserve,
        include_stem=include,
        inplace=inplace,
    )
    assert (result is tree) == inplace
    assert result.treenode.name == ("R" if require else "ABC")
    assert result.treenode.dist == ((9 if require else 5) if include else 0)
    expected = 8 if preserve else 5
    assert result.distance.get_tip_distance_matrix()[0, 1] == expected
    if not inplace:
        assert _snapshot(tree) == before


@pytest.mark.parametrize("method", ["prune", "extract_subtree"])
@pytest.mark.parametrize("value", ["yes", 1, None, []])
def test_invalid_flag_does_not_mutate(method, value):
    """Reject invalid switches before any in-place pruning edit."""
    tree = _tree()
    before = _snapshot(tree)
    kwargs = {"inplace": True} if method == "prune" else {}
    with pytest.raises(ToytreeError, match="include_stem must be Boolean"):
        getattr(tree.mod, method)("a", "b", include_stem=value, **kwargs)
    assert _snapshot(tree) == before


@pytest.mark.parametrize("partition", [0, 0.25, 1])
def test_bisect_assignments_unchanged(partition):
    """Bisect explicitly retains incoming lengths despite extraction's new default."""
    tree = _tree()
    first, second = tree.mod.bisect("R", dist_partition=partition)
    assert first.treenode.dist == pytest.approx(15 * partition)
    assert second.treenode.dist == pytest.approx(15 * (1 - partition))
    clade, _ = tree.mod.bisect("a", "b")
    assert clade.treenode.dist == 3
