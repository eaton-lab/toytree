"""Structural and feature ownership guarantees for iterative copying."""

import sys
from copy import deepcopy

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("shape", ["baltree", "unittree", "imbtree"])
@pytest.mark.parametrize("size", [1, 30, 500, 10000])
def test_structural_copy(shape, size):
    """Check structural copy."""
    tree = toytree.tree("a;") if size == 1 else getattr(toytree.rtree, shape)(size)
    limit = sys.getrecursionlimit()
    copied = tree.copy()
    assert sys.getrecursionlimit() == limit
    assert copied.nnodes == tree.nnodes
    for old, new in zip(tree, copied):
        assert new is not old
        assert (new.idx, new.name, new.dist, new.height, new._x) == (
            old.idx,
            old.name,
            old.dist,
            old.height,
            old._x,
        )
        assert [n.idx for n in old.children] == [n.idx for n in new.children]
        assert all(child.up is new for child in new.children)
        assert copied[new.idx] is new
    for name in ("mod", "distance", "pcm", "enum", "annotate"):
        assert getattr(copied, name)._tree is copied


def test_features_and_existing_memo():
    """Check features and existing memo."""
    tree = toytree.tree("((a,b),c);")
    shared = {"array": np.arange(3)}
    shared["self"] = shared
    for node in tree:
        node.extra = shared
        node.owner = tree
    tree.focal = tree[0]
    tree.features_alias = tree[0].__dict__
    for graph in ([tree, tree[0]], [tree[0], tree]):
        result = deepcopy(graph)
        copied = result[0] if isinstance(result[0], toytree.ToyTree) else result[1]
        assert copied.focal is copied[0]
        assert copied.features_alias is copied[0].__dict__
        assert all(n.owner is copied for n in copied)
        assert all(n.extra is copied[0].extra for n in copied)
        assert copied[0].extra["self"] is copied[0].extra
        assert not np.shares_memory(copied[0].extra["array"], shared["array"])
    source = toytree.mtree([tree])
    source.treelist.append(source.treelist[0])
    mt = source.copy()
    assert mt.treelist[0] is mt.treelist[1]
    assert mt.treelist[0] is not tree


def test_detach_and_failure_preserve_source():
    """Check detach and failure preserve source."""
    tree = toytree.rtree.imbtree(1000)
    node = tree[-2]
    parent = node.up
    copied = node.copy(detach=True)
    assert copied.up is None
    assert node.up is parent
    assert node in parent.children

    class Failure:
        def __deepcopy__(self, memo):
            raise RuntimeError("cannot copy")

    node.extra = Failure()
    for operation in (tree.copy, node.copy, lambda: node.copy(detach=True)):
        with pytest.raises(RuntimeError, match="cannot copy"):
            operation()
        assert node.up is parent
        assert node in parent.children


def test_manual_nodes_unary_polytomy_and_slots():
    """Check manual nodes unary polytomy and slots."""

    class SpecialNode(toytree.Node):
        __slots__ = ("payload",)

    root = SpecialNode("root")
    root.payload = [1]
    current = root
    for _ in range(2000):
        child = toytree.Node("same")
        current._add_child(child)
        current = child
    for name in "abc":
        current._add_child(toytree.Node(name))
    clone = current.copy()
    assert clone.name == current.name
    assert len(clone.children) == 3
    newroot = clone.get_treenode()
    assert type(newroot) is SpecialNode
    assert newroot.payload == [1]
    assert newroot.payload is not root.payload


def test_detach_external_feature_reference():
    """Check detach external feature reference."""
    tree = toytree.tree("((a,b),c);")
    node = tree[0]
    node.external = tree.treenode
    copied = node.copy(detach=True)
    assert copied.up is None
    assert copied.external is not tree.treenode
    assert node.up is not None


def test_tree_state_and_copy_returning_operations():
    """Keep cached state and mutable metadata independent without reindexing."""
    tree = toytree.tree("((a:1,b:2):3,c:4):5;")
    tree.edge_features.add("custom")
    tree._feature_metadata["custom"] = {"units": ["example"]}
    tree[-1]._dist = 5
    tree[-1]._x = 42
    tree[-1]._height = 99
    copied = tree.copy()
    assert copied[-1]._x == 42
    assert copied[-1]._height == 99
    assert copied[-1].dist == 5
    copied._feature_metadata["custom"]["units"].append("changed")
    copied.edge_features.add("another")
    assert tree._feature_metadata["custom"]["units"] == ["example"]
    assert "another" not in tree.edge_features
    changed = copied.mod.rotate_node("a", "b")
    assert changed is not copied
    assert [n.name for n in tree.get_mrca_node("a", "b").children] == ["a", "b"]


def test_preseeded_memo_and_no_update(monkeypatch):
    """Honor caller memo entries and never invoke the tree constructor or update."""
    tree = toytree.tree("((a,b),c);")
    tree.extra = [1]
    sentinel = object()

    def fail(*args, **kwargs):
        raise AssertionError("must not rebuild")

    monkeypatch.setattr(toytree.ToyTree, "_update", fail)
    monkeypatch.setattr(toytree.ToyTree, "__init__", fail)
    copied = deepcopy(tree, {id(tree.extra): sentinel})
    assert copied.extra is sentinel
    assert copied.nnodes == tree.nnodes


def test_direct_deepcopy_root_and_detached_tip():
    """Direct deepcopy and singleton detached copies use the same safe path."""
    tree = toytree.rtree.imbtree(10000)
    copied = deepcopy(tree.treenode)
    assert copied.up is None
    assert sum(1 for _ in copied.traverse()) == tree.nnodes
    tip = tree[0].copy(detach=True)
    assert tip.name == tree[0].name
    assert tip.up is None
    assert tip.children == ()
