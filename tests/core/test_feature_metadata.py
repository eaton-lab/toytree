"""Feature identity survives validated data transfers and native transport."""

import pickle

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.io.src.transport.binary import (
    BINARY_TREE_MAGIC_V1,
    deserialize_tree_binary,
    serialize_tree_binary,
)
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Return a small tree with stable node identities."""
    return toytree.tree("((a:1,b:1):1,c:2);")


def test_single_feature_metadata_roundtrip_and_copy(tree):
    """Copies and pandas transfers preserve independent metadata."""
    metadata = {"state_labels": ("wet", "dry"), "notes": {"description": ["habitat"]}}
    series = pd.Series(["wet", "dry", "wet"], index=["a", "b", "c"], name="X")
    result = tree.set_node_data("X", series, metadata=metadata)
    assert "X" not in tree.features
    metadata["notes"]["description"].append("changed")
    fetched = result.get_tip_data("X")
    assert fetched.attrs["metadata"]["notes"]["description"] == ["habitat"]
    copied = tree.set_node_data("X", fetched)
    assert copied.feature_metadata == result.feature_metadata
    inspection = copied.feature_metadata
    inspection["X"]["notes"]["description"].append("other")
    assert copied.feature_metadata == result.feature_metadata
    cloned = copied.copy()
    cloned.set_node_data("X", metadata={}, inplace=True)
    assert cloned.feature_metadata == {}
    assert "X" in copied.feature_metadata


def test_dataframe_transfer_rename_column_extraction_and_clear(tree):
    """Metadata follows source columns through renaming and explicit clearing."""
    source = tree.set_node_data(
        "X", {"a": "wet", "b": "dry"}, metadata={"state_labels": ("wet", "dry")}
    )
    source = source.set_node_data("mass", default=2, metadata={"notes": {"units": "g"}})
    frame = source.get_node_data(["X", "mass"])
    result = tree.set_node_data_from_dataframe(
        frame, query_column="index", table_headers=["habitat", "weight"]
    )
    assert result.feature_metadata["habitat"] == source.feature_metadata["X"]
    assert result.feature_metadata["weight"] == {"notes": {"units": "g"}}
    extracted = tree.set_node_data("X", frame["X"])
    assert extracted.feature_metadata["X"] == source.feature_metadata["X"]
    result = result.set_node_data_from_dataframe(
        frame,
        query_column="index",
        table_headers=["habitat", "weight"],
        metadata={"weight": {}},
    )
    assert "weight" not in result.feature_metadata
    assert "habitat" in result.feature_metadata


def test_categorical_dtype_import_retains_unobserved_categories(tree):
    """Importing a categorical column retains its complete declared state space."""
    column = pd.Series(
        pd.Categorical(["wet", "dry", "wet"], categories=["dry", "wet", "unknown"]),
        index=["a", "b", "c"],
    )
    result = tree.set_node_data_from_dataframe(
        pd.DataFrame({"X": column}), query_column="index"
    )
    assert result.feature_metadata["X"] == {
        "state_labels": ("dry", "wet", "unknown"),
        "type": "categorical",
    }


@pytest.mark.parametrize("inplace", [False, True])
def test_failed_dataframe_update_is_atomic(tree, inplace):
    """A later invalid column cannot leave earlier columns partially assigned."""
    tree.set_node_data(
        "X", default="wet", metadata={"state_labels": ("wet", "dry")}, inplace=True
    )
    before = tree.get_node_data().copy(deep=True)
    metadata = tree.feature_metadata
    with pytest.raises(ToytreeError, match="absent"):
        tree.set_node_data_from_dataframe(
            pd.DataFrame({"new_feature": [1], "X": ["invalid"]}, index=["a"]),
            query_column="index",
            inplace=inplace,
        )
    pd.testing.assert_frame_equal(tree.get_node_data(), before)
    assert tree.feature_metadata == metadata


def test_tuple_dataframe_import_and_posterior_relabel_guard(tree):
    """Tuple imports preserve labels; partial updates cannot relabel retained rows."""
    metadata = {"state_labels": ("wet", "dry"), "type": "probabilities"}
    frame = pd.DataFrame({"p": [(0.2, 0.8), (1.0, 0.0)]}, index=["a", "b"])
    result = tree.set_node_data_from_dataframe(
        frame, query_column="index", metadata={"p": metadata}
    )
    assert result.get_nodes("a")[0].p == (0.2, 0.8)
    reversed_metadata = dict(metadata, state_labels=("dry", "wet"))
    with pytest.raises(ToytreeError, match="replacing all"):
        result.set_node_data(
            "p", {"a": (0.8, 0.2)}, metadata=reversed_metadata, inplace=True
        )
    assert result.feature_metadata["p"] == metadata
    updated = result.set_node_data(
        "p", {"a": (0.8, 0.2), "b": (0.0, 1.0)}, metadata=reversed_metadata
    )
    assert updated.feature_metadata["p"] == reversed_metadata


@pytest.mark.parametrize("value", [(0.5,), (-0.1, 1.1), (np.nan, 1), (0.4, 0.4), "bad"])
def test_invalid_probability_values_leave_tree_unchanged(tree, value):
    """Reject invalid probability rows before assigning values or metadata."""
    with pytest.raises(ToytreeError):
        tree.set_node_data(
            "p",
            {"a": value},
            metadata={"state_labels": ("a", "b"), "type": "probabilities"},
            inplace=True,
        )
    assert "p" not in tree.features
    assert tree.feature_metadata == {}


@pytest.mark.parametrize(
    "labels", [("a", "a"), (1, "b"), (False, True), (), ("a", None)]
)
def test_invalid_labels_rejected(tree, labels):
    """Reject duplicate, missing, mixed, or Boolean state declarations."""
    with pytest.raises(ToytreeError):
        tree.set_node_data("X", metadata={"state_labels": labels}, inplace=True)
    assert tree.feature_metadata == {}


def test_unrecognized_dataframe_feature_rejected(tree):
    """Catch metadata keys that do not identify a destination column."""
    with pytest.raises(ToytreeError, match="destination"):
        tree.set_node_data_from_dataframe(
            pd.DataFrame({"X": [1]}), metadata={"wrong": {}}
        )


def test_removal_and_topology_operations_preserve_feature_metadata(tree):
    """Topology edits preserve labels and feature removal clears them."""
    tree = tree.set_node_data(
        "X", default="wet", metadata={"state_labels": ("wet", "dry")}
    )
    for result in (
        tree.copy(),
        tree.mod.prune("a", "b"),
        tree.mod.extract_subtree("a", "b"),
        tree.mod.root("a"),
    ):
        assert result.feature_metadata == tree.feature_metadata
    assert tree.remove_features("X").feature_metadata == {}
    assert "X" in tree.feature_metadata


def test_binary_metadata_roundtrip_and_legacy_reader(tree):
    """V3 carries tuple labels and V1 root-only payloads remain readable."""
    tree = tree.set_node_data(
        "p",
        default=(0.2, 0.8),
        metadata={"state_labels": ("wet", "dry"), "type": "probabilities"},
    )
    payload = serialize_tree_binary(tree)
    assert payload.startswith(b"TOYTREE_BIN_V3\n")
    restored = deserialize_tree_binary(payload)
    assert restored.feature_metadata == tree.feature_metadata
    assert restored[0].p == tree[0].p
    legacy = deserialize_tree_binary(BINARY_TREE_MAGIC_V1 + pickle.dumps(tree.treenode))
    assert legacy.feature_metadata == {}
    assert legacy[0].p == tree[0].p


def test_renaming_does_not_borrow_another_columns_metadata(tree):
    """Renaming an unannotated column must not import a neighbor's labels."""
    table = pd.DataFrame({"source": [12.5], "habitat": ["wet"]}, index=["a"])
    table.attrs["feature_metadata"] = {"habitat": {"state_labels": ("wet", "dry")}}
    result = tree.set_node_data_from_dataframe(
        table,
        query_column="index",
        table_headers=["habitat", "renamed_habitat"],
    )
    assert "habitat" not in result.feature_metadata
    assert result.feature_metadata["renamed_habitat"]["state_labels"] == ("wet", "dry")


def test_explicit_metadata_replaces_carried_and_retained_entries(tree):
    """Explicit metadata wins without retaining unrelated old descriptive keys."""
    tree = tree.set_node_data(
        "X", default="wet", metadata={"notes": {"description": "old"}}
    )
    incoming = pd.Series(["wet"], index=["a"])
    incoming.attrs["metadata"] = {"notes": {"description": "carried"}}
    result = tree.set_node_data(
        "X", incoming, metadata={"state_labels": ("wet", "dry")}
    )
    assert result.feature_metadata["X"] == {"state_labels": ("wet", "dry")}
    assert tree.set_node_data("X", incoming).feature_metadata["X"] == {
        "notes": {"description": "carried"}
    }


def test_model_wide_attrs_are_not_per_column_metadata(tree):
    """Global state_labels must not label liability or unrelated character columns."""
    table = pd.DataFrame({"state": [0, 1], "liability": [-0.3, 1.2]}, index=["a", "b"])
    table.attrs["state_labels"] = (0, 1)
    result = tree.set_node_data_from_dataframe(table, query_column="index")
    assert result.feature_metadata == {}
    assert result.get_nodes("a")[0].liability == -0.3


@pytest.mark.parametrize("entry", [None, "units", []])
def test_dataframe_metadata_entries_must_be_mappings(tree, entry):
    """Reject malformed per-column entries before modifying the tree."""
    with pytest.raises(ToytreeError, match="must be a mapping"):
        tree.set_node_data_from_dataframe(
            pd.DataFrame({"X": [1]}, index=["a"]),
            query_column="index",
            metadata={"X": entry},
            inplace=True,
        )
    assert "X" not in tree.features
