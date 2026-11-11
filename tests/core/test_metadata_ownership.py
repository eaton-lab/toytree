"""Behavioral metadata owns edge identity; notes never control computation."""

import pickle

import pandas as pd
import pytest

import toytree
from toytree.data._src.metadata import METADATA_TAGS
from toytree.io.src.transport.binary import (
    BINARY_TREE_MAGIC_V1,
    BINARY_TREE_MAGIC_V2,
    deserialize_tree_binary,
    serialize_tree_binary,
)
from toytree.utils import ToytreeError


def example():
    return toytree.tree("((a:1,b:2):3,(c:4,d:5):6);")


def test_ownership_has_one_source_and_live_view():
    tree = example()
    view = tree.edge_features
    tree.set_node_data(
        "rate", default=2, metadata={"association": "edge"}, inplace=True
    )
    assert "rate" in view
    assert "edge_features" not in tree.__dict__
    view.add("tag")
    assert tree.feature_metadata["tag"] == {"association": "edge"}
    assert isinstance(view | {"extra"}, set)
    assert isinstance(view.copy(), set)
    view.discard("rate")
    assert "rate" not in tree.feature_metadata
    tree.edge_features = {"new"}
    assert set(view) == {"dist", "support", "new"}
    view.clear()
    assert set(view) == {"dist", "support"}


def test_view_bulk_mutation_is_atomic():
    tree = example()
    tree.edge_features.add("tag")
    before = tree.feature_metadata
    with pytest.raises(ToytreeError):
        tree.edge_features.update({"valid", "name"})
    assert tree.feature_metadata == before
    tree.edge_features &= {"tag"}
    assert set(tree.edge_features) == {"dist", "support", "tag"}
    tree.edge_features -= {"tag", "support"}
    assert set(tree.edge_features) == {"dist", "support"}
    with pytest.raises(KeyError):
        tree.edge_features.pop()


@pytest.mark.parametrize(
    "metadata",
    [
        {"units": "g"},
        {"value_knd": "categorical"},
        {"association": "tip"},
        {"notes": []},
        {"notes": {1: "invalid"}},
    ],
)
def test_bad_tags_fail_before_inplace_mutation(metadata):
    tree = example()
    with pytest.raises(ToytreeError):
        tree.set_node_data("X", default=3, metadata=metadata, inplace=True)
    assert tree.feature_metadata == {}
    assert "X" not in tree.features


@pytest.mark.parametrize(
    "feature,association",
    [("dist", "node"), ("support", "node"), ("name", "edge"), ("height", "edge")],
)
def test_builtin_associations_are_fixed(feature, association):
    with pytest.raises(ToytreeError):
        example().set_node_data(feature, metadata={"association": association})


def test_clearing_interpretation_preserves_ownership():
    tree = example().set_node_data(
        "rate", default=2, edge=True, metadata={"notes": {"units": "g"}}
    )
    cleared = tree.set_node_data("rate", metadata={})
    assert cleared.feature_metadata["rate"] == {"association": "edge"}
    demoted = cleared.set_node_data("rate", metadata={"association": "node"})
    assert "rate" not in demoted.edge_features
    with pytest.raises(ToytreeError, match="conflicts"):
        tree.set_node_data("rate", edge=True, metadata={"association": "node"})
    assert tree.feature_metadata["rate"]["notes"] == {"units": "g"}


def test_notes_do_not_interpret_values():
    tree = example().set_node_data(
        "X",
        default="arbitrary",
        metadata={"notes": {"state_labels": ["a", "b"], "units": "g"}},
    )
    assert tree[0].X == "arbitrary"
    assert METADATA_TAGS["notes"]["consumers"] == ()
    frame = tree.get_node_data(["X", "name"])
    copied = example().set_node_data_from_dataframe(frame, query_column="index")
    assert copied.feature_metadata == tree.feature_metadata
    frame.attrs["feature_metadata"]["X"]["notes"]["units"] = "kg"
    assert copied.feature_metadata["X"]["notes"]["units"] == "g"


def test_binary_v3_and_legacy_v2_migration():
    tree = example().set_node_data(
        "tag", default=4, edge=True, metadata={"notes": {"units": "g"}}
    )
    payload = serialize_tree_binary(tree)
    assert payload.startswith(b"TOYTREE_BIN_V3\n")
    restored = deserialize_tree_binary(payload)
    assert restored.feature_metadata == tree.feature_metadata
    assert restored.edge_features == tree.edge_features
    old = BINARY_TREE_MAGIC_V2 + pickle.dumps(
        {"root": tree.treenode, "feature_metadata": {"tag": {"units": "g"}}}
    )
    restored = deserialize_tree_binary(old)
    assert restored.feature_metadata == {"tag": {"notes": {"units": "g"}}}
    assert (
        "tag" not in restored.edge_features
    )  # Old transport omitted this information.
    oldest = deserialize_tree_binary(BINARY_TREE_MAGIC_V1 + pickle.dumps(tree.treenode))
    assert oldest.feature_metadata == {}


def test_legacy_full_tree_state_migrates_and_rejects_conflicts():
    tree = example()
    state = dict(
        tree.__dict__,
        edge_features={"dist", "support", "tag"},
        _feature_metadata={"tag": {"units": "g"}},
    )
    other = object.__new__(toytree.ToyTree)
    other.__setstate__(state)
    assert other.feature_metadata == {
        "tag": {"association": "edge", "notes": {"units": "g"}}
    }
    state["_feature_metadata"]["tag"]["association"] = "node"
    with pytest.raises(ToytreeError, match="Conflicting"):
        object.__new__(toytree.ToyTree).__setstate__(state)


def test_edge_data_and_notes_survive_rooting_copy_and_transport():
    tree = example().set_node_data(
        "tag",
        {4: "ab", 5: "cd"},
        metadata={"association": "edge", "notes": {"source": "known split"}},
    )
    before = tree.feature_metadata
    for result in [
        tree.copy(),
        tree.root("a"),
        tree.unroot(),
        tree.mod.prune("a", "b", "c"),
        tree.mod.extract_subtree("a", "b"),
        pickle.loads(pickle.dumps(tree)),
    ]:
        assert result.feature_metadata == before
        assert "tag" in result.edge_features
    rooted = tree.root("a")
    assert any(getattr(n, "tag", None) == "ab" for n in rooted)
    rooted.set_node_data("tag", metadata={"notes": {"source": "changed"}}, inplace=True)
    assert tree.feature_metadata == before


def test_dataframe_invalid_later_schema_is_atomic():
    tree = example()
    table = pd.DataFrame({"good": [1], "bad": [2]}, index=["a"])
    with pytest.raises(ToytreeError):
        tree.set_node_data_from_dataframe(
            table,
            query_column="index",
            metadata={"good": {"association": "edge"}, "bad": {"typo": True}},
            inplace=True,
        )
    assert tree.feature_metadata == {}
    assert "good" not in tree.features


def test_clearing_probability_interpretation_retains_edge_ownership():
    tree = example().set_node_data(
        "posterior",
        default=(0.25, 0.75),
        edge=True,
        metadata={"state_labels": ("x", "y"), "type": "probabilities"},
    )
    result = tree.set_node_data("posterior", metadata={})
    assert result.feature_metadata["posterior"] == {"association": "edge"}
    assert result[0].posterior == (0.25, 0.75)


def test_native_v3_rejects_unknown_tags_and_invalid_values():
    from toytree.io.src.transport.binary import BINARY_TREE_MAGIC

    tree = example().set_node_data("x", default="wet")
    for metadata in ({"x": {"units": "g"}}, {"x": {"state_labels": ("dry",)}}):
        data = BINARY_TREE_MAGIC + pickle.dumps(
            {"root": tree.treenode, "feature_metadata": metadata}
        )
        with pytest.raises(ToytreeError):
            deserialize_tree_binary(data)
