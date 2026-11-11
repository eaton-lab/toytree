"""Shared data editing, deterministic declarations, loading and inspection."""

import io
import json
import sys

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.data._src.interchange import export_record, import_record
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Tree."""
    return toytree.tree("((a:1,b:1):1,c:2);")


@pytest.mark.parametrize(
    "values,expected",
    [
        (["wet", "dry", "wet"], ("dry", "wet")),
        ([10, 2, -1], (-1, 2, 10)),
        ([np.int64(2), None, np.int64(1)], (1, 2)),
    ],
)
def test_infer_categorical_complete_values(tree, values, expected):
    """Infer categorical complete values."""
    result = tree.set_node_data("X", dict(enumerate(values)))
    result = result.set_node_data("X", metadata={"type": "categorical"})
    assert result.feature_metadata["X"]["state_labels"] == expected
    assert "X" not in tree.features
    restored = toytree.tree(result.write(features=["X"], include_metadata=True))
    assert restored.feature_metadata == result.feature_metadata


@pytest.mark.parametrize(
    "values",
    [[], [None, np.nan], [True, False], [np.bool_(True)], [1, "1"], [1.0], [[1, 2]]],
)
def test_invalid_inference_is_atomic(tree, values):
    """Invalid inference is atomic."""
    before = tree.write(include_metadata=True)
    with pytest.raises(ToytreeError, match="infer categorical"):
        tree.set_node_data(
            "X",
            dict(enumerate(values)),
            metadata={"type": "categorical"},
            inplace=True,
        )
    assert tree.write(include_metadata=True) == before
    assert "X" not in tree.features


def test_metadata_updates_retained_values_and_declarations(tree):
    """Metadata updates retained values and declarations."""
    tree = tree.set_node_data(
        "X",
        {0: "b", 1: "a"},
        metadata={
            "state_labels": ["b", "a", "unobserved"],
            "association": "edge",
            "notes": {"source": "old", "units": "class"},
        },
    )
    patched = tree.set_node_data(
        "X",
        metadata={
            "type": "categorical",
            "notes": {"source": "new"},
        },
        metadata_mode="update",
    )
    assert patched.feature_metadata["X"] == {
        "state_labels": ("b", "a", "unobserved"),
        "association": "edge",
        "type": "categorical",
        "notes": {"source": "new", "units": "class"},
    }
    assert (
        patched.set_node_data("X", metadata={}, metadata_mode="update").feature_metadata
        == patched.feature_metadata
    )
    assert patched.set_node_data("X", metadata={}).feature_metadata["X"] == {
        "association": "edge"
    }
    with pytest.raises(ToytreeError):
        patched.set_node_data("X", {2: "unexpected"}, inplace=True)
    assert not hasattr(patched[2], "X")
    assert tree.feature_metadata["X"]["notes"]["source"] == "old"


def test_inference_accounts_for_retained_values(tree):
    """Inference accounts for retained values."""
    tree = tree.set_node_data("X", {0: "z"})
    tree = tree.set_node_data("X", {1: "a"}, metadata={"type": "categorical"})
    assert tree.feature_metadata["X"]["state_labels"] == ("a", "z")


def test_probabilities_never_infer_or_relabel(tree):
    """Probabilities never infer or relabel."""
    with pytest.raises(ToytreeError, match="requires state_labels"):
        tree.set_node_data(
            "P", {0: (0.1, 0.9)}, metadata={"type": "probabilities"}
        )
    tree = tree.set_node_data(
        "P",
        {0: (0.1, 0.9)},
        metadata={
            "type": "probabilities",
            "state_labels": ["a", "b"],
        },
    )
    with pytest.raises(ToytreeError, match="replacing all"):
        tree.set_node_data(
            "P",
            metadata={"state_labels": ["b", "a"]},
            metadata_mode="update",
            inplace=True,
        )
    assert tree.feature_metadata["P"]["state_labels"] == ("a", "b")


def test_persisted_declarations_remain_strict(tree):
    """Persisted declarations remain strict."""
    from toytree.data._src.metadata import validate_metadata
    from toytree.io.src.trees._values import pack

    tree = tree.set_node_data("X", {0: "a"})
    with pytest.raises(ToytreeError, match="requires state_labels"):
        validate_metadata({"type": "categorical"})
    record = export_record(tree, list(tree), ["X"])
    record["metadata"]["X"] = pack({"type": "categorical"})
    with pytest.raises(ToytreeError, match="requires state_labels"):
        import_record(tree, record)


@pytest.mark.parametrize("inplace", [False, True])
def test_dataframe_update_and_replace(tree, inplace):
    """Dataframe update and replace."""
    tree = tree.set_node_data("X", default=7)
    original_node = tree[0]
    table = pd.DataFrame({"X": pd.Series([None], index=["a"], dtype=object)})
    result = tree.set_node_data_from_dataframe(table, inplace=inplace)
    assert result[0].X is None
    assert all(n.X == 7 for n in list(result)[1:])
    assert result[0] is original_node if inplace else result[0] is not original_node
    replacement = tree.set_node_data_from_dataframe(table, replace=True)
    assert replacement[0].X is None
    assert all(np.isnan(n.X) for n in list(replacement)[1:])


def test_dataframe_metadata_precedence_and_atomicity(tree):
    """Dataframe metadata precedence and atomicity."""
    tree = tree.set_node_data("X", {0: "a"}, metadata={"notes": {"source": "old"}})
    frame = pd.DataFrame({"X": ["b"]}, index=["b"])
    frame.attrs["feature_metadata"] = {"X": {"notes": {"carried": True}}}
    updated = tree.set_node_data_from_dataframe(
        frame, metadata={"X": {"type": "categorical"}}, metadata_mode="update"
    )
    assert updated.feature_metadata["X"]["state_labels"] == ("a", "b")
    assert updated.feature_metadata["X"]["notes"] == {"source": "old"}
    carried = tree.set_node_data_from_dataframe(frame, metadata_mode="update")
    assert carried.feature_metadata["X"]["notes"] == {"carried": True}
    invalid = pd.DataFrame({"Y": [1], "X": ["bad"]}, index=["a"])
    before = updated.write(features=["X"], include_metadata=True)
    with pytest.raises(ToytreeError):
        updated.set_node_data_from_dataframe(invalid, inplace=True)
    assert "Y" not in updated.features
    assert updated.write(features=["X"], include_metadata=True) == before


@pytest.mark.parametrize("source_kind", ["path", "text-stream", "byte-stream"])
def test_load_column_dtypes_and_query_resolution(
    tree, tmp_path, source_kind, monkeypatch, capsys
):
    """Load table types and query resolution."""
    from toytree.data._src import interchange

    text = "query\tcode\tvalue\nname:a\t001\t1\n~^b$\tNA\t\nunknown\t002\t3\n"
    if source_kind == "path":
        source = tmp_path / "data.tsv"
        source.write_text(text)
        kwargs = {}
    else:
        source = (
            io.StringIO(text)
            if source_kind == "text-stream"
            else io.BytesIO(text.encode())
        )
        kwargs = {"format": "table"}
    original = interchange.resolve_query
    calls = []

    def tracked(*args, **kw):
        calls.append(args[1])
        return original(*args, **kw)

    monkeypatch.setattr(interchange, "resolve_query", tracked)
    result = tree.load_data(source, allow_unmatched=True, **kwargs)
    assert calls == ["name:a", "~^b$", "unknown"]
    assert capsys.readouterr().err.count("unknown") == 1
    assert result[0].code == "001" and result[1].code == "NA"
    assert result[1].value is None
    assert type(result[0].value) is int


def test_load_json_inplace_and_failure(tree):
    """Load json inplace and failure."""
    source = tree.set_node_data("X", {0: (2**70, -0.0, None)})
    record = export_record(source, list(source), ["X"])
    nodes = list(tree)
    result = tree.load_data(
        io.StringIO(json.dumps(record)), format="json", inplace=True
    )
    assert result is tree and list(tree) == nodes
    assert tree[0].X == source[0].X and not hasattr(tree[1], "X")
    assert np.signbit(tree[0].X[1])
    record["tree"][0]["name"] = "wrong"
    with pytest.raises(ToytreeError):
        tree.load_data(io.StringIO(json.dumps(record)), format="json", inplace=True)
    assert tree[0].X == source[0].X


def test_load_failures_do_not_modify_tree(tree):
    """Load failures do not modify tree."""
    text = "name\tgood\tbad\na\t1\twrong\n"
    tree = tree.set_node_data(
        "bad", default="right", metadata={"type": "categorical"}
    )
    with pytest.raises(ToytreeError):
        tree.load_data(io.StringIO(text), format="table", inplace=True)
    assert "good" not in tree.features
    with pytest.raises(ToytreeError, match="Specify format"):
        tree.load_data(io.StringIO(text))
    with pytest.raises(ToytreeError, match="Table options"):
        tree.load_data(io.StringIO("{}"), format="json", replace=True)


def test_inspection_views_and_exact_values(tree):
    """Inspection views and exact values."""
    tree = tree.set_node_data("X", {0: None, 1: 2**70})
    values = tree.get_node_data("X", nodes=[1, 0], dtype=object)
    assert list(values.index) == [0, 1]
    assert values.iloc[0] is None and type(values.iloc[1]) is int
    summary = tree.get_node_data("X", view="metadata", nodes=[0, 2])
    assert summary.loc["X", ["present", "missing", "absent"]].tolist() == [1, 1, 1]
    tree = tree.set_node_data(
        "P",
        {0: (0.25, 0.75)},
        metadata={
            "type": "probabilities",
            "state_labels": (2, 1),
        },
    )
    long = tree.get_node_data("P", nodes=[1, 0], view="long")
    assert list(long.state) == [2, 1, 2, 1]
    assert all(type(v) is int for v in long.state)
    assert long.probability.tolist() == [0.25, 0.75, None, None]
    assert tree.get_node_data("P", nodes=[], view="long").empty
    assert tree.get_node_data("X", nodes=[]).empty
    assert tree.get_node_data([], view="metadata").empty


def test_public_loader_does_not_import_cli(tree, tmp_path):
    """Public loader does not import cli."""
    # Strong isolation is checked in the CLI suite's subprocess test as well.
    path = tmp_path / "data.csv"
    path.write_text("name,X\na,1\n")
    before = {m for m in sys.modules if m.startswith("toytree.cli")}
    assert tree.load_data(path)[0].X == 1
    assert {m for m in sys.modules if m.startswith("toytree.cli")} == before


@pytest.mark.parametrize("route", ["series", "dataframe"])
def test_explicit_categorical_uses_carried_unused_states(tree, route):
    """An explicit interpretation preserves a pandas categorical declaration."""
    column = pd.Series(
        pd.Categorical(["b"], categories=["b", "a", "unused"]), index=["a"], name="X"
    )
    result = (
        tree.set_node_data("X", column, metadata={"type": "categorical"})
        if route == "series" else tree.set_node_data_from_dataframe(
            column.to_frame(), metadata={"X": {"type": "categorical"}},
        )
    )
    assert result.feature_metadata["X"]["state_labels"] == ("b", "a", "unused")
