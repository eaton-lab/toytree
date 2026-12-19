# ruff: noqa: D103
"""Collection ownership, atomic edits, predicates, and shared selections."""

import numpy as np
import pytest

import toytree
from toytree.core.multitree import _normalize_tree_indices


def tree():
    return toytree.tree("((a:1,b:1)AB:1,(c:1,d:1)CD:1)R:3;", internal_labels="name")


def snapshot(member):
    return (
        member.write(
            features=set(member.features) - {"idx", "height"}, include_metadata=True
        ),
        [
            (id(n), id(n.up), tuple(map(id, n.children)), n.idx, n.height)
            for n in member
        ],
        member.feature_metadata,
    )


def test_constructor_owns_list_but_shares_trees():
    source = [tree()]
    mtree = toytree.MultiTree(source)
    source.append(tree())
    assert len(mtree) == 1
    assert mtree[0] is source[0]
    assert list(mtree)[0] is source[0]
    sliced = mtree[:]
    assert isinstance(sliced, list) and sliced[0] is source[0]
    sliced.clear()
    assert len(mtree) == 1


def test_parser_copy_and_deepcopy_alias_contract():
    original = tree().set_node_data("values", {"a": [1, 2]})
    parsed = toytree.mtree([original, original])
    assert parsed[0] is not original and parsed[1] is not parsed[0]
    mtree = toytree.MultiTree([original, original])
    copied = mtree.copy()
    assert copied[0] is copied[1] and copied[0] is not original
    copied[0][0].values.append(3)
    assert original[0].values == [1, 2]
    assert parsed[0][0].values == [1, 2]


@pytest.mark.parametrize("bad", [None, "(a,b);", {}, {1, 2}, [None], ["(a,b);"]])
def test_invalid_constructor(bad):
    with pytest.raises(toytree.ToytreeError, match="ordered iterable|member"):
        toytree.MultiTree(bad)


@pytest.mark.parametrize(
    "method,args",
    [
        ("copy", {}),
        ("root", {}),
        ("unroot", {}),
        ("write", {}),
        ("get_unique_topologies", {}),
        ("all_tree_topologies_same", {}),
        ("all_tree_tips_aligned", {}),
        ("all_tree_tip_labels_same", {}),
        ("get_tip_labels", {}),
        ("draw", {}),
        ("draw_cloud_tree", {}),
        ("get_consensus_tree", {}),
        ("get_consensus_features", {"tree": tree()}),
    ],
)
def test_invalid_mutable_member(method, args):
    mtree = toytree.MultiTree([tree()])
    mtree.treelist.append(None)
    with pytest.raises(toytree.ToytreeError, match="member at index 1"):
        getattr(mtree, method)(**args)


@pytest.mark.parametrize("method", ["root", "unroot"])
@pytest.mark.parametrize("failure", ["later_member", "prepare", "metadata"])
def test_failed_edit_preserves_every_member_and_cache(method, failure, monkeypatch):
    from toytree.mod._src import _validation

    mtree = toytree.MultiTree([tree(), tree()])
    mtree._draw_fixed_order_cache["sentinel"] = ["a", "b", "c", "d"]
    if failure == "later_member":
        mtree[1][0]._dist = -1
    elif failure == "metadata":
        mtree[1]._feature_metadata["X"] = {
            "type": "probabilities",
            "state_labels": [0, 1],
        }
        mtree[1][0].X = [0.3, 0.3]
    before = [snapshot(t) for t in mtree] if failure != "metadata" else None
    original_nodes = [t.treenode for t in mtree]
    original_dicts = [t.__dict__.copy() for t in mtree]
    if failure == "prepare":
        original = _validation.prepare_tree_state
        copied = mtree.copy()
        monkeypatch.setattr(mtree, "copy", lambda: copied)
        # Fail on the outer preparation of member two, after member one
        # has completed all edits and preparation. Inner tree edits also
        # use prepare_tree_state, but operate on different work objects.
        original_dicts = [t.__dict__.copy() for t in mtree]

        def fail_late(result):
            if result is copied[1]:
                raise ValueError("final preparation failed")
            return original(result)

        monkeypatch.setattr(_validation, "prepare_tree_state", fail_late)
    with pytest.raises((ValueError, toytree.ToytreeError)):
        getattr(mtree, method)(*(["a"] if method == "root" else []), inplace=True)
    assert [t.treenode for t in mtree] == original_nodes
    assert [t.__dict__ for t in mtree] == original_dicts
    if before is not None:
        assert [snapshot(t) for t in mtree] == before
    assert mtree._draw_fixed_order_cache == {"sentinel": ["a", "b", "c", "d"]}


@pytest.mark.parametrize("method", ["root", "unroot"])
@pytest.mark.parametrize("inplace", [False, True])
def test_edit_sharing_identity_and_cache(method, inplace):
    original = tree()
    mtree = toytree.MultiTree([original, original])
    before = snapshot(original)
    mtree._draw_fixed_order_cache["old"] = ["a", "b", "c", "d"]
    expected = getattr(original, method)(*(["a"] if method == "root" else []))
    result = getattr(mtree, method)(
        *(["a"] if method == "root" else []), inplace=inplace
    )
    assert result[0] is result[1]
    assert (result is mtree) == inplace
    assert (result[0] is original) == inplace
    assert result[0].write() == expected.write()
    assert result._draw_fixed_order_cache == {}
    if not inplace:
        assert snapshot(original) == before
        assert "old" in mtree._draw_fixed_order_cache


def test_node_selectors_remap_only_for_shared_owner():
    original = tree()
    mtree = toytree.MultiTree([original, original])
    assert mtree.root(original[0])[0].write() == original.root("a").write()
    for collection in [toytree.MultiTree([original, tree()]), toytree.MultiTree([])]:
        with pytest.raises(toytree.ToytreeError, match="use names"):
            collection.root(original[0])
    with pytest.raises(toytree.ToytreeError, match="use names"):
        mtree.root(tree()[0])


@pytest.mark.parametrize("query", [("a",), ("~^[ab]$",), (0, 1)])
def test_queries_resolve_per_original_member(query):
    mtree = toytree.MultiTree([tree(), toytree.tree("((d:1,c:1):1,(b:1,a:1):1);")])
    expected = [t.root(*query).write() for t in mtree]
    assert [t.write() for t in mtree.root(*query)] == expected


@pytest.mark.parametrize(
    "method,arg",
    [
        ("root", "inplace"),
        ("unroot", "inplace"),
        ("get_unique_topologies", "include_root"),
        ("all_tree_topologies_same", "include_root"),
    ],
)
@pytest.mark.parametrize("value", [1, 0, "False", None, np.array([True])])
def test_boolean_rejection(method, arg, value):
    with pytest.raises(toytree.ToytreeError, match="Boolean"):
        getattr(toytree.MultiTree([tree()]), method)(**{arg: value})


def test_numpy_booleans_and_empty_edits():
    mtree = toytree.MultiTree([tree()])
    assert mtree.all_tree_topologies_same(include_root=np.bool_(False))
    assert mtree.unroot(inplace=np.bool_(True)) is mtree
    empty = toytree.MultiTree([])
    assert empty.root(inplace=True) is empty
    assert len(empty.unroot()) == 0
    assert empty.get_unique_topologies() == []
    with pytest.raises(toytree.ToytreeError, match="root_dist"):
        empty.root(root_dist=-1)
    with pytest.raises(toytree.ToytreeError, match="structural"):
        empty.root(edge_features=["name"])


@pytest.mark.parametrize("name", ["rtol", "atol"])
@pytest.mark.parametrize(
    "value", [-1, np.nan, np.inf, True, np.bool_(False), "0.1", [0.1]]
)
def test_tolerance_validation(name, value):
    with pytest.raises(toytree.ToytreeError, match=name):
        toytree.MultiTree([tree()]).all_tree_tips_aligned(**{name: value})


def test_alignment_uses_only_tips_and_zero_reference():
    mtree = toytree.MultiTree([tree(), toytree.tree("(a:2,b:2,c:2);")])
    assert mtree.all_tree_tips_aligned(atol=0)
    assert any(n.height > 0 for n in mtree[0])
    mtree[1][0]._height = 0.001
    assert not mtree.all_tree_tips_aligned(rtol=1e6, atol=0)
    assert mtree.all_tree_tips_aligned(atol=np.float64(0.01))
    assert toytree.MultiTree([toytree.tree("a:2;")]).all_tree_tips_aligned()


def test_tip_multiplicities_and_topology_identity():
    a = toytree.tree("(a,a,b);")
    assert toytree.MultiTree([a, a.copy()]).all_tree_tip_labels_same()
    assert not toytree.MultiTree(
        [a, toytree.tree("(a,b,b);")]
    ).all_tree_tip_labels_same()
    for method in ("all_tree_topologies_same", "get_unique_topologies"):
        with pytest.raises(toytree.ToytreeError, match="unique"):
            getattr(toytree.MultiTree([a]), method)()
        with pytest.raises(toytree.ToytreeError, match="nonempty"):
            getattr(toytree.MultiTree([toytree.tree("(a,);")]), method)()


def test_topology_grouping_order_and_references():
    a = tree()
    b = a.root("a")
    c = toytree.tree("((a,c),(b,d));")
    mtree = toytree.MultiTree([a, c, b, c.copy()])
    groups = mtree.get_unique_topologies()
    assert groups == [(a, 2), (c, 2)]
    assert len(mtree.get_unique_topologies(include_root=True)) == 3
    assert toytree.MultiTree([a, b]).all_tree_topologies_same()
    assert not toytree.MultiTree([a, b]).all_tree_topologies_same(include_root=True)
    assert not toytree.MultiTree(
        [a, toytree.tree("(x,y,z);")]
    ).all_tree_topologies_same()


@pytest.mark.parametrize("indices", [[True], [np.bool_(False)], [1.5], ["0"], [0, 99]])
@pytest.mark.parametrize("method", ["draw", "draw_cloud_tree"])
def test_complete_drawing_selection_validation(indices, method):
    mtree = toytree.MultiTree([tree()])
    with pytest.raises(toytree.ToytreeError, match="idxs"):
        getattr(mtree, method)(
            idxs=indices, **({"shape": (1, 1)} if method == "draw" else {})
        )
    assert not mtree._draw_fixed_order_cache


def test_shared_index_order_duplicates_and_empty_modes():
    assert _normalize_tree_indices([np.int64(-1), 0, 0], 2, caller="test") == [-1, 0, 0]
    mtree = toytree.MultiTree([tree()])
    assert mtree.draw(idxs=[])[2] == []
    with pytest.raises(toytree.ToytreeError, match="at least one"):
        mtree.draw_cloud_tree(idxs=[])


def test_edge_feature_iterable_is_reused_for_all_members():
    first = tree().set_node_data("rate", default=2)
    second = first.copy()
    mtree = toytree.MultiTree([first, second])
    result = mtree.root("a", edge_features=iter(["rate"]))
    expected = [t.root("a", edge_features=["rate"]) for t in mtree]
    for actual, wanted in zip(result, expected):
        assert actual.write(features=["rate"]) == wanted.write(features=["rate"])


@pytest.mark.parametrize("value", [True, np.bool_(False), "False", 1.0])
def test_drawing_shared_axes_requires_boolean(value):
    mtree = toytree.MultiTree([tree()])
    if isinstance(value, (bool, np.bool_)):
        assert len(mtree.draw(shape=(1, 1), shared_axes=value)[2]) == 1
    else:
        with pytest.raises(toytree.ToytreeError, match="shared_axes"):
            mtree.draw(shared_axes=value)


def test_large_tolerance_and_invalid_empty_edit_options():
    mtree = toytree.MultiTree([])
    with pytest.raises(toytree.ToytreeError, match="finite"):
        mtree.all_tree_tips_aligned(atol=10**1000)
    with pytest.raises(toytree.ToytreeError, match="feature names"):
        mtree.root(edge_features=1)
    assert len(mtree.root(edge_features=["rate"])) == 0


@pytest.mark.parametrize("query", [True, np.bool_(False), 1.5, ["a"], "~["])
def test_empty_root_rejects_invalid_selector_syntax(query):
    with pytest.raises(toytree.ToytreeError, match="selector"):
        toytree.MultiTree([]).root(query)


@pytest.mark.parametrize("newick", ["a;", "(a:0,b:0,c:0);", "(((a:1):1,b:2):1,c:3):7;"])
def test_unroot_small_shapes_matches_public_single_tree(newick):
    original = toytree.tree(newick)
    expected = original.unroot()
    actual = toytree.MultiTree([original]).unroot()[0]
    assert actual.write() == expected.write()
    np.testing.assert_array_equal(
        actual.distance.get_tip_distance_matrix(),
        original.distance.get_tip_distance_matrix(),
    )


@pytest.mark.parametrize("nexus", [False, True])
def test_edited_metadata_roundtrips_and_drawing(nexus):
    t = tree().set_node_data(
        "state",
        {"a": "x"},
        metadata={"type": "categorical", "state_labels": ["x", "y"]},
    )
    t = t.set_node_data(
        "prob",
        {"c": (0.25, 0.75)},
        metadata={
            "type": "probabilities",
            "state_labels": ["x", "y"],
            "association": "edge",
        },
    )
    mtree = toytree.MultiTree([t, t.copy()])
    mtree.root("a", inplace=True)
    for member in mtree:
        assert member.treenode.dist == t.root("a").treenode.dist
    text = mtree.write(
        features=["state", "prob", "name", "support"],
        include_metadata=True,
        nexus=nexus,
    )
    restored = toytree.mtree(text)
    for original, recovered in zip(mtree, restored):
        assert original.feature_metadata == recovered.feature_metadata
        for a, b in zip(original, recovered):
            assert a.name == b.name and a.dist == b.dist
            for feature in ("state", "prob"):
                assert hasattr(a, feature) == hasattr(b, feature)
                if hasattr(a, feature):
                    assert getattr(a, feature) == getattr(b, feature)
    assert len(restored.draw(shape=(1, 2), fixed_order=True)[2]) == 2
    restored.unroot(inplace=True)
    assert len(restored.draw(shape=(1, 2), fixed_order=True)[2]) == 2
