"""Independent invariants for modification inputs and successful edits."""

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError


def example():
    return toytree.tree("((a:1,b:2)AB:2,(c:2,d:1)CD:2)R;")


def snapshot(tree):
    return [
        (
            n.name,
            n.dist,
            n.height,
            n.up.idx if n.up else None,
            tuple(c.idx for c in n.children),
        )
        for n in tree
    ]


def distances(tree):
    return {
        (a, b): tree.distance.get_node_distance(a, b)
        for a in tree.get_tip_labels()
        for b in tree.get_tip_labels()
    }


def consistent(tree):
    assert tree.treenode.up is None
    assert len(set(tree)) == tree.nnodes
    for n in tree:
        assert n.dist >= 0 and np.isfinite(n.dist)
        for c in n.children:
            assert c.up is n
            assert n.height - c.height == pytest.approx(c.dist)


@pytest.mark.parametrize(
    "method,kwargs",
    [
        ("edges_scale_to_root_height", {"treeheight": -1}),
        ("edges_scale_to_root_height", {"treeheight": np.inf}),
        ("edges_multiplier", {"alpha": 0}),
        ("edges_slider", {"prop": 1}),
        ("edges_slider", {"root": True}),
        ("edges_set_node_heights", {"data": {"R": 0}}),
        ("edges_set_node_heights", {"data": {"~[ab]": 1}}),
        ("add_internal_node", {"query": ("R",), "dist": -1}),
        ("add_child_node", {"query": ("AB",), "dist": np.nan}),
        ("add_internal_node_and_child", {"query": ("a",), "dist": -1}),
        ("resolve_node", {"query": ("R",), "splits": [["a"], ["b"]], "dist": -1}),
        ("drop_tips", {"query": ("a", "b", "c", "d")}),
        ("remove_nodes", {"query": ("a", "b", "c", "d")}),
        ("remove_nodes", {"query": ("a", "AB", "CD", "R")}),
    ],
)
def test_invalid_edits_are_atomic(method, kwargs):
    tree = example()
    before = snapshot(tree)
    kwargs = kwargs.copy()
    query = kwargs.pop("query", ())
    with pytest.raises((ToytreeError, ValueError)):
        getattr(tree.mod, method)(*query, **kwargs, inplace=True)
    assert snapshot(tree) == before


def test_gamma_multiplier_is_dimensionless():
    tree = example()
    alpha, seed = 3, 12
    expected = np.random.default_rng(seed).gamma(alpha, 1 / alpha)
    result = tree.mod.edges_multiplier(alpha=alpha, seed=seed)
    for a, b in zip(tree, result):
        assert b.dist == pytest.approx(a.dist * expected)
    taller = tree.mod.edges_scale_to_root_height(100)
    scaled = taller.mod.edges_multiplier(alpha=alpha, seed=seed)
    assert scaled.treenode.height / taller.treenode.height == pytest.approx(expected)
    draws = np.random.default_rng(12).gamma(alpha, 1 / alpha, 100000)
    assert draws.mean() == pytest.approx(1, abs=0.01)


def test_scale_slide_and_alignment():
    tree = example()
    before = snapshot(tree)
    scaled = tree.mod.edges_scale_to_root_height(12)
    for pair, value in distances(tree).items():
        assert distances(scaled)[pair] == pytest.approx(value * 3)
    slid = tree.mod.edges_slider(seed=2)
    assert slid.treenode.height == tree.treenode.height
    assert {n.name: n.height for n in slid[: slid.ntips]} == {
        n.name: n.height for n in tree[: tree.ntips]
    }
    aligned = tree.mod.edges_extend_tips_to_align()
    assert all(n.height == 0 for n in aligned[: aligned.ntips])
    for t in [scaled, slid, aligned]:
        consistent(t)
    assert snapshot(tree) == before


def test_grafting_failure_donor_and_name_collision():
    tree = example()
    tree[0].name = "PARENT@@@@@"
    donor = toytree.tree("(x:1,y:1);")
    before, source = snapshot(tree), snapshot(donor)
    with pytest.raises(ToytreeError):
        tree.mod.add_internal_node_and_subtree(
            "b",
            subtree=donor,
            subtree_stem_dist=100,
            subtree_rescale=True,
            inplace=True,
        )
    assert snapshot(tree) == before
    result = tree.mod.add_internal_node_and_subtree(
        "b", subtree=donor, parent_name="P", subtree_stem_dist=0.5
    )
    assert snapshot(donor) == source
    assert result.get_nodes("P")[0].up is not None
    consistent(result)


def test_merge_callback_failure_and_representative():
    tree = toytree.tree("((a:1,b:1)X:2,(c:1,d:1)Y:2)R;")
    before = snapshot(tree)

    def broken(node):
        node.name = "changed"
        raise ValueError("callback failed")

    with pytest.raises(ValueError, match="callback failed"):
        tree.mod.merge_nodes(broken, inplace=True)
    assert snapshot(tree) == before
    tree = tree.set_node_data(
        "group", {"a": "one", "b": "one", "c": "two", "d": "three"}
    )
    result = tree.mod.merge_nodes("group")
    assert set(result.get_tip_labels()) == {"a", "c", "d"}
    assert result.distance.get_node_distance("a", "c") == 6
    consistent(result)


@pytest.mark.parametrize("method", ["iter_nni_n", "iter_spr_n"])
def test_quartet_neighborhood_against_all_three_splits(method):
    source = toytree.tree("((a,b),(c,d));")
    expected = {
        toytree.tree("((a,c),(b,d));").get_topology_id(),
        toytree.tree("((a,d),(b,c));").get_topology_id(),
    }
    actual = list(getattr(source.mod, method)(n=1, order="sorted"))
    assert {t.get_topology_id() for t in actual} == expected
    assert len(actual) == 2
    assert list(getattr(source.mod, method)(n=2)) == []
    for t in actual:
        consistent(t)


@pytest.mark.parametrize("method", ["move_nni", "move_spr", "move_nni_n", "move_spr_n"])
def test_invalid_move_does_not_unroot_input(method):
    tree = toytree.tree("((a,b,c),d);")
    before = snapshot(tree)
    with pytest.raises(ToytreeError):
        getattr(toytree.mod, method)(tree, inplace=True)
    assert snapshot(tree) == before


def test_pruning_preserves_retained_distances_and_drops_unselected_tips():
    tree = example()
    before = distances(tree)
    for result in [tree.mod.prune("a", "c", "d"), tree.mod.drop_tips("b")]:
        assert set(result.get_tip_labels()) == {"a", "c", "d"}
        for pair, value in distances(result).items():
            assert value == pytest.approx(before[pair])
        consistent(result)


@pytest.mark.parametrize("fraction", [0, 0.25, 1])
def test_bisect_root_endpoints_and_metadata(fraction):
    tree = example()
    tree.edge_features.add("tag")
    before = snapshot(tree)
    left, right = tree.mod.bisect("R", dist_partition=fraction)
    assert set(left.get_tip_labels()) == {"a", "b"}
    assert set(right.get_tip_labels()) == {"c", "d"}
    assert left.treenode.dist == pytest.approx(4 * fraction)
    assert right.treenode.dist == pytest.approx(4 * (1 - fraction))
    assert "tag" in left.edge_features and "tag" in right.edge_features
    assert snapshot(tree) == before
    consistent(left)
    consistent(right)


def test_nni_retains_nonunit_internal_length():
    tree = toytree.tree("((a:1,b:1):7,c:2,d:2);")
    result = toytree.mod.move_nni(tree, seed=4)
    assert sorted(n.dist for n in result if not n.is_root()) == [1, 1, 2, 2, 7]
    consistent(result)


def test_height_assignments_keep_time_origin():
    tree = example()
    before = snapshot(tree)
    with pytest.raises(ToytreeError):
        tree.mod.edges_set_node_heights(
            {n.name: n.height + 1 for n in tree}, inplace=True
        )
    assert snapshot(tree) == before
