"""Representation and interpretation share one vocabulary across public routes."""

import base64
import io
import json

import pandas as pd
import pytest

import toytree
from toytree.data._src.interchange import export_record
from toytree.data._src.metadata.schema import migrate_metadata
from toytree.io.src.trees._values import pack, unpack
from toytree.utils import ToytreeError


@pytest.mark.parametrize("obsolete", ["value_kind", "value-kind"])
def test_obsolete_interpretation_is_rejected_at_all_metadata_boundaries(obsolete):
    """Old declarations cannot silently become descriptive notes or lose meaning."""
    tree = toytree.tree("(a:1,b:1);").set_node_data("X", default="wet")
    metadata = {obsolete: "categorical", "state_labels": ("wet", "dry")}
    original = tree.write(features=["X"], include_metadata=True)
    with pytest.raises(ToytreeError, match="interpretation with 'type'"):
        tree.set_node_data("X", metadata=metadata, inplace=True)
    series = pd.Series(["dry", "wet"], index=["a", "b"], name="X")
    series.attrs["metadata"] = metadata
    with pytest.raises(ToytreeError, match="interpretation with 'type'"):
        tree.set_node_data("X", series, inplace=True)
    with pytest.raises(ToytreeError, match="interpretation with 'type'"):
        tree.set_node_data_from_dataframe(
            series.to_frame(), metadata={"X": metadata}, inplace=True
        )
    with pytest.raises(ToytreeError, match="interpretation with 'type'"):
        migrate_metadata(metadata)
    record = export_record(tree, list(tree), ["X"])
    record["metadata"]["X"] = pack(metadata)
    with pytest.raises(ToytreeError, match="interpretation with 'type'"):
        tree.load_data(io.StringIO(json.dumps(record)), format="json", inplace=True)
    # Encode this intentionally obsolete envelope explicitly: the writer rejects it.
    for version in (1, 2):
        payload = {"features": {"X": metadata}, "internal_labels": "support"}
        if version == 2:
            payload["typed_values"] = True
        encoded = base64.urlsafe_b64encode(json.dumps(payload).encode()).decode()
        text = (
            "(a[&X=wet]:1,b[&X=wet]:1)[&X=wet]"
            f"[&&TOYTREE:metadata_v{version}={encoded}];"
        )
        with pytest.raises(ToytreeError, match="interpretation with 'type'"):
            toytree.tree(text)
    assert tree.write(features=["X"], include_metadata=True) == original


def test_dtype_inspection_describes_mixed_values_without_coercion():
    """Observed representations are independent of scientific interpretation."""
    tree = toytree.tree("(a,b);").set_node_data("X", [1, "001", None])
    inspection = tree.get_node_data("X", view="metadata")
    assert list(inspection.columns) == [
        "association", "dtype", "type", "state_labels",
        "present", "missing", "absent", "notes",
    ]
    assert inspection.loc["X", "dtype"] == "NoneType, int, str"
    assert inspection.loc["X", "type"] == ""
    assert [pack(v) for v in tree.get_node_data("X", dtype=object)] == [
        pack(1), pack("001"), pack(None),
    ]
    assert tree[2].X is None
    assert tree.feature_metadata == {}


def test_type_metadata_and_user_names_remain_distinct_in_json_and_newick():
    """Changing reserved metadata keys must not rewrite feature names or notes."""
    base = toytree.tree("(a,b);")
    tree = base.set_node_data(
        "type", ["wet", "dry", "wet"],
        metadata={"type": "categorical", "notes": {"value_kind": "literal"}},
    ).set_node_data("value_kind", default="arbitrary feature")
    record = export_record(tree, list(tree), ["type", "value_kind"])
    metadata = unpack(record["metadata"]["type"])
    assert metadata["type"] == "categorical"
    assert metadata["notes"] == {"value_kind": "literal"}
    assert "value_kind" not in metadata
    restored_json = base.load_data(io.StringIO(json.dumps(record)), format="json")
    for nexus in (False, True):
        restored = toytree.tree(tree.write(
            features=["type", "value_kind"], include_metadata=True, nexus=nexus,
        ))
        assert restored.feature_metadata == restored_json.feature_metadata
        assert restored.feature_metadata == tree.feature_metadata
        assert [node.type for node in restored] == ["wet", "dry", "wet"]
        assert all(node.value_kind == "arbitrary feature" for node in restored)
