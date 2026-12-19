"""Seeded NNI acceleration must retain historical topology and data behavior."""

import numpy as np
import pytest

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.nni_engine.reference_moves')


def signature(tree):
    """Include order, lengths and metadata, not only an unrooted topology hash."""
    return [
        (
            n.name,
            n.dist,
            str(n.support),
            n.up.idx if n.up else None,
            tuple(c.idx for c in n.children),
        )
        for n in tree
    ]


@pytest.mark.parametrize("size", [4, 7, 15])
@pytest.mark.parametrize("rooted", [False, True])
@pytest.mark.parametrize("steps", [1, 3, 8])
def test_walk_matches_reference(size, rooted, steps):
    """Draw exactly the same neighbor at each step without enumerating trees."""
    tree = toytree.rtree.unittree(size, seed=12)
    if not rooted:
        tree = tree.unroot()
    for node in tree:
        node._dist = (node.idx % 4) / 10
        node.name = f"n{node.idx}"
        node.support = 0.9
    tree._update()
    for seed in (0, 4, 12):
        expected = reference.move_nni_n(tree, n=steps, seed=seed)
        actual = tree.mod.move_nni_n(n=steps, seed=seed)
        assert signature(actual) == signature(expected)
        assert set(tree).isdisjoint(actual)


@pytest.mark.parametrize("inplace", [False, True])
def test_walk_copies_once_and_keeps_global_updates(monkeypatch, inplace):
    """Avoid neighbor copies while preserving one global update per NNI."""
    tree = toytree.rtree.unittree(20, seed=1).unroot()
    original_copy, original_update = toytree.ToyTree.copy, toytree.ToyTree._update
    calls = {"copy": 0, "update": 0}

    def copy(self):
        calls["copy"] += 1
        return original_copy(self)

    def update(self):
        calls["update"] += 1
        return original_update(self)

    monkeypatch.setattr(toytree.ToyTree, "copy", copy)
    monkeypatch.setattr(toytree.ToyTree, "_update", update)
    tree.mod.move_nni_n(n=5, seed=12, inplace=inplace)
    assert calls == {"copy": 1, "update": 5 + int(inplace)}


def test_move_and_iterator_order_and_features():
    """Preserve unaffected node payloads and independent output ownership."""
    tree = toytree.tree("((a:1,b:2)AB:3,(c:4,d:5)CD:6,e:7)R;")
    tree[0].payload = {"items": [1, 2], "node": tree[1]}
    before = signature(tree)
    expected = list(reference.move_nni_iter_old(tree))
    actual = list(toytree.mod._src.tree_move.move_nni_iter_old(tree))
    assert [signature(t) for t in actual] == [signature(t) for t in expected]
    for a, b in zip(actual, expected):
        tip = a.get_nodes("a")[0]
        assert tip.payload["node"] is a.get_nodes("b")[0]
        assert tip.payload["items"] is not tree[0].payload["items"]
        np.testing.assert_array_equal(a.get_node_data("dist"), b.get_node_data("dist"))
    for seed in range(8):
        assert signature(
            toytree.mod.move_nni(tree, seed=seed, name="new")
        ) == signature(reference.move_nni(tree, seed=seed, name="new"))
    assert signature(tree) == before


def test_walk_atomic_failure(monkeypatch):
    """A failure after one successful step cannot partly edit the caller's tree."""
    from toytree.mod._src import tree_move

    tree = toytree.rtree.unittree(10, seed=2)
    before = signature(tree)
    nodes = tuple(tree)
    original = tree_move._apply_nni
    calls = []

    def fail(tree, node, pick, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise RuntimeError("injected failure")
        return original(tree, node, pick, **kwargs)

    monkeypatch.setattr(tree_move, "_apply_nni", fail)
    with pytest.raises(RuntimeError, match="injected"):
        tree.mod.move_nni_n(n=3, seed=3, inplace=True)
    assert signature(tree) == before
    assert tuple(tree) == nodes
