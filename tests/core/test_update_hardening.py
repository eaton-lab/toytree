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










@pytest.mark.parametrize("length", [0.0, float("inf"), float("-inf"), float("nan")])
def test_update_keeps_length_policy(length):
    """Structural checking does not introduce a new branch-length policy."""
    tree = toytree.tree("(a,b);")
    tree[0]._dist = length
    functions()["update"](tree)
    expected = [(n._height, n._x, n._idx) for n in tree]
    tree._update()
    np.testing.assert_equal([(n._height, n._x, n._idx) for n in tree], expected)
