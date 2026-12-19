"""Declared pandas semantics survive validated transfers without value guessing."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.io.src.transport.binary import (
    deserialize_tree_binary,
    serialize_tree_binary,
)
from toytree.utils import ToytreeError


def import_column(tree, column, route, **kwargs):
    """Exercise both public import paths with the same column declaration."""
    if route == "series":
        return tree.set_node_data("habitat", column, **kwargs)
    metadata = kwargs.pop("metadata", None)
    return tree.set_node_data_from_dataframe(
        column.to_frame(), query_column="index",
        metadata=None if metadata is None else {"habitat": metadata}, **kwargs,
    )


@pytest.mark.parametrize("route", ["series", "dataframe"])
@pytest.mark.parametrize("labels", [("dry", "wet", "unknown"), (2, 0, 1)])
@pytest.mark.parametrize("ordered", [False, True])
def test_categorical_declaration_and_roundtrips(route, labels, ordered):
    """Keep missing and unobserved states without inventing ordinal semantics."""
    tree = toytree.tree("((a:1,b:1):1,c:2);")
    column = pd.Series(
        pd.Categorical(
            [labels[1], None, labels[0]], categories=labels, ordered=ordered,
        ),
        index=["a", "b", "c"], name="habitat",
    )
    before = column.copy(deep=True)
    result = import_column(tree, column, route)
    expected = {"state_labels": labels, "type": "categorical"}
    assert result.feature_metadata == {"habitat": expected}
    assert pd.isna(result.get_nodes("b")[0].habitat)
    assert result.get_nodes("a")[0].habitat == labels[1]
    assert "habitat" not in tree.features
    pd.testing.assert_series_equal(column, before)
    assert column.attrs == before.attrs == {}

    series = result.get_node_data("habitat")
    frame = result.get_node_data(["name", "habitat"])
    assert series.attrs["metadata"] == expected
    assert frame.attrs["feature_metadata"] == result.feature_metadata
    from_series = tree.set_node_data("habitat", series)
    assert from_series.feature_metadata == result.feature_metadata
    assert tree.set_node_data_from_dataframe(
        frame, query_column="index"
    ).feature_metadata == result.feature_metadata
    assert deserialize_tree_binary(
        serialize_tree_binary(result)
    ).feature_metadata == result.feature_metadata
    restored = toytree.tree(result.write(features=["habitat"], include_metadata=True))
    assert restored.feature_metadata == result.feature_metadata
    assert restored.get_nodes("a")[0].habitat == labels[1]
    series.attrs["metadata"]["state_labels"] = ("changed",)
    assert result.feature_metadata["habitat"] == expected


@pytest.mark.parametrize("route", ["series", "dataframe"])
def test_metadata_precedence_and_association(route):
    """Explicit and carried dictionaries replace dtype semantics, even if empty."""
    tree = toytree.tree("(a:1,b:1);").set_node_data(
        "habitat", default="dry", edge=True,
        metadata={"notes": {"source": "retained"}},
    )
    column = pd.Series(
        pd.Categorical(["dry", "wet"], categories=["dry", "wet"]),
        index=["a", "b"], name="habitat",
    )
    assert import_column(tree, column, route).feature_metadata["habitat"] == {
        "association": "edge", "state_labels": ("dry", "wet"),
        "type": "categorical",
    }
    for carried in ({"notes": {"source": "carried"}}, {}):
        column.attrs["feature_metadata"] = {"habitat": carried}
        result = import_column(tree, column, route)
        assert result.feature_metadata["habitat"] == {**carried, "association": "edge"}
        explicit = {"notes": {"source": "explicit"}}
        result = import_column(tree, column, route, metadata=explicit)
        assert result.feature_metadata["habitat"] == {**explicit, "association": "edge"}
        cleared = import_column(tree, column, route, metadata={})
        assert cleared.feature_metadata["habitat"] == {"association": "edge"}
        assert column.attrs["feature_metadata"]["habitat"] == carried
        assert explicit == {"notes": {"source": "explicit"}}
    assert tree.feature_metadata["habitat"]["notes"] == {"source": "retained"}


def test_series_attrs_override_categorical_dtype():
    """A Series's own metadata takes precedence over inherited declarations."""
    column = pd.Series(pd.Categorical(["wet"]), index=["a"], name="X")
    column.attrs["metadata"] = {}
    column.attrs["feature_metadata"] = {"X": {"notes": {"source": "table"}}}
    result = toytree.tree("(a,b);").set_node_data("X", column)
    assert result.feature_metadata == {}


def test_renamed_categorical_columns_keep_source_declarations():
    """Inference follows source columns; explicit metadata uses destination names."""
    table = pd.DataFrame({
        "original": pd.Categorical(["wet"], categories=["dry", "wet"]),
        "number": [1],
    }, index=["a"])
    before = table.copy(deep=True)
    result = toytree.tree("(a,b);").set_node_data_from_dataframe(
        table, query_column="index", table_headers=["habitat", "count"],
        metadata={"count": {"notes": {"units": "individuals"}}},
    )
    assert result.feature_metadata["habitat"] == {
        "state_labels": ("dry", "wet"), "type": "categorical",
    }
    assert result.feature_metadata["count"] == {"notes": {"units": "individuals"}}
    pd.testing.assert_frame_equal(table, before)
    assert table.attrs == {}


@pytest.mark.parametrize("route", ["series", "dataframe"])
@pytest.mark.parametrize("values", [
    ["dry", "wet"], [0, 1], [0.2, np.nan], [True, False],
    [(0.2, 0.8), (0.6, 0.4)],
])
def test_plain_values_do_not_imply_semantics(route, values):
    """Numbers, names, flags, and vectors carry no automatic scientific meaning."""
    column = pd.Series(values, index=["a", "b"], name="habitat")
    result = import_column(toytree.tree("(a,b);"), column, route)
    assert result.feature_metadata == {}


@pytest.mark.parametrize("route", ["series", "dataframe"])
@pytest.mark.parametrize("labels", [[True, False], [0.1, 0.2],
                                      [pd.Timestamp("2020-01-01")], [1, "dry"]])
def test_invalid_categorical_declarations_are_atomic(route, labels):
    """Reject unsupported state labels before changing any input tree data."""
    tree = toytree.tree("(a,b);").set_node_data("kept", default=1)
    column = pd.Series(pd.Categorical([labels[0]], categories=labels),
                       index=["a"], name="habitat")
    before = tree.get_node_data()
    with pytest.raises(ToytreeError, match="all strings or all integers"):
        if route == "series":
            import_column(tree, column, route, inplace=True)
        else:
            frame = column.to_frame()
            frame.insert(0, "kept", 99)
            tree.set_node_data_from_dataframe(frame, query_column="index", inplace=True)
    pd.testing.assert_frame_equal(tree.get_node_data(), before)
    assert tree.feature_metadata == {}
