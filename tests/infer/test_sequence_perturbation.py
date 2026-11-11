"""Differential checks against the unchanged public NNI enumerator."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_perturbation import (
    _sample_nni_neighbor,
    _sorted_nni_moves,
)


@pytest.mark.parametrize("n", [4, 5, 6, 10, 30])
@pytest.mark.parametrize("shape", ["balanced", "ladder", "random"])
def test_descriptor_order_and_every_selected_tree(n, shape):
    """Check every neighbor against enumeration, including node metadata."""
    if shape == "balanced":
        tree = toytree.rtree.baltree(n)
    elif shape == "ladder":
        tree = toytree.rtree.imbtree(n)
    else:
        tree = toytree.rtree.random_topology(n, seed=123)
    for node in tree:
        node.name = f"taxon {node.idx},'é" if node.is_leaf() else f"internal{node.idx}"
        node._dist = node.idx / 13
        node.support = 0.7
        node.custom = [node.idx]
    tree._update()
    before = tree.write()
    expected = list(toytree.mod.iter_nni_n(tree, n=1, order="sorted"))
    moves = _sorted_nni_moves(tree.unroot())
    assert [m[0] for m in moves] == [t.get_topology_id() for t in expected]

    class Choose:
        def __init__(self, index):
            self.index = index

        def integers(self, size):
            assert size == len(expected)
            return self.index

    for index, old in enumerate(expected):
        new = _sample_nni_neighbor(tree, Choose(index))
        assert new.write() == old.write()
        assert new.get_topology_id() == old.get_topology_id()
        for a, b in zip(new, old):
            assert a.name == b.name
            assert a.dist == b.dist
            np.testing.assert_equal(a.support, b.support)
            assert a.idx == b.idx
            assert [c.idx for c in a.children] == [c.idx for c in b.children]
            assert getattr(a, "custom", None) == getattr(b, "custom", None)
        new[0].custom.append("owned")
    assert tree.write() == before
    assert all(node.custom == [node.idx] for node in tree)


def test_seeded_repeated_walk_and_rng_state():
    """Keep repeated moves and the next random draw identical."""
    old = new = toytree.rtree.random_topology(12, seed=71).unroot()
    first, second = np.random.default_rng(57), np.random.default_rng(57)
    for _ in range(12):
        neighbors = list(toytree.mod.iter_nni_n(old, n=1, order="sorted"))
        old = neighbors[int(first.integers(len(neighbors)))]
        new = _sample_nni_neighbor(new, second)
        assert new.write() == old.write()
    assert first.bit_generator.state == second.bit_generator.state


def test_only_selected_neighbor_is_updated(monkeypatch):
    """Descriptor construction never creates or updates trial trees."""
    tree = toytree.rtree.random_topology(30, seed=71).unroot()
    original = toytree.ToyTree._update
    calls = []

    def counted(self):
        calls.append(self)
        return original(self)

    monkeypatch.setattr(toytree.ToyTree, "_update", counted)
    result = _sample_nni_neighbor(tree, np.random.default_rng(57))
    assert calls == [result]
