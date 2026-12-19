"""Schema-preserving text exchange and delimiter-safe tree records."""

import base64
import json

import pytest

import toytree
from toytree.io.src.trees._schema import PREFIX
from toytree.utils import ToytreeError


def tagged():
    tree = toytree.tree("(('a b':1,c:2):3,d:4);")
    tree = tree.set_node_data(
        "habitat",
        default="wet",
        metadata={
            "state_labels": ("wet", "dry", "unknown"),
            "type": "categorical",
            "notes": {"description": "Unicode α [x], apostrophe ' and ;", "units": "g"},
        },
    )
    return tree.set_node_data(
        "rate",
        {0: 1, 1: 2, 2: 3, 3: 4},
        metadata={"association": "edge", "notes": {"source": "example"}},
    )


@pytest.mark.parametrize("nexus", [False, True])
def test_text_roundtrip_preserves_schema_and_values(nexus):
    tree = tagged()
    text = tree.write(features=["habitat", "rate"], include_metadata=True, nexus=nexus)
    restored = toytree.tree(text)
    assert restored.get_tip_labels() == tree.get_tip_labels()
    assert restored.feature_metadata == tree.feature_metadata
    assert restored.edge_features == tree.edge_features
    assert list(restored.get_node_data("habitat")) == list(
        tree.get_node_data("habitat")
    )
    assert list(restored.get_node_data("rate")[:-1]) == [1, 2, 3, 4]


def test_plain_output_has_no_envelope_and_does_not_restore_interpretation():
    tree = tagged()
    text = tree.write(features=["habitat", "rate"])
    assert "&&TOYTREE" not in text
    restored = toytree.tree(text)
    assert restored.feature_metadata == {"rate": {"association": "edge"}}
    assert "habitat" not in restored.feature_metadata


def test_only_serialized_features_receive_schema():
    tree = tagged()
    restored = toytree.tree(tree.write(features=["rate"], include_metadata=True))
    assert restored.feature_metadata == {"rate": tree.feature_metadata["rate"]}


@pytest.mark.parametrize("nexus", [False, True])
def test_multitree_independent_schemas(nexus):
    a = tagged()
    b = a.set_node_data("habitat", metadata={"notes": {"source": "second"}})
    text = toytree.mtree([a, b]).write(
        features=["habitat", "rate"], include_metadata=True, nexus=nexus
    )
    result = toytree.mtree(text)
    assert result[0].feature_metadata == a.feature_metadata
    assert result[1].feature_metadata == b.feature_metadata


def test_probability_rows_restore_tuple_identity():
    tree = toytree.tree("(a,b);").set_node_data(
        "p",
        default=(0.2, 0.8),
        metadata={"state_labels": ("x", "y"), "type": "probabilities"},
    )
    restored = toytree.tree(tree.write(features=["p"], include_metadata=True))
    assert restored.feature_metadata == tree.feature_metadata
    assert restored[0].p == (0.2, 0.8)


def envelope(features):
    return (
        PREFIX
        + base64.urlsafe_b64encode(json.dumps({"features": features}).encode()).decode()
        + "]"
    )


@pytest.mark.parametrize(
    "suffix",
    [
        "[&&TOYTREE:metadata_v2=abc]",
        PREFIX + "not base64]",
        envelope({"absent": {"notes": {}}}),
        envelope({"x": {"typo": "oops"}}),
        envelope({"x": {"association": "edge"}}),
        envelope({"x": {"state_labels": ["a", "b"]}}),
        envelope({"x": []}),
        envelope({"x": {"notes": []}}),
    ],
)
def test_malformed_or_conflicting_schemas_rejected(suffix):
    with pytest.raises(ToytreeError):
        toytree.tree("(a[&x=1],b[&x=2])" + suffix + ";")


def test_nested_and_duplicate_envelopes_rejected():
    e = envelope({})
    for text in ["(a" + e + ",b);", "(a,b)" + e + e + ";"]:
        with pytest.raises(ToytreeError):
            toytree.tree(text)


@pytest.mark.parametrize(
    "notes", [{"object": object()}, {"tuple": (1, 2)}, {"bad": float("nan")}]
)
def test_unsupported_notes_fail_before_overwriting_file(tmp_path, notes):
    path = tmp_path / "tree.nwk"
    path.write_text("untouched")
    tree = tagged().set_node_data("habitat", metadata={"notes": notes})
    with pytest.raises(ToytreeError):
        tree.write(path, features=["habitat"], include_metadata=True)
    assert path.read_text() == "untouched"


def test_quoted_labels_comments_and_adjacent_records():
    text = "('a; b, c':1,'O''Brien':2)[&note={x;y}];(d:3,e:4);"
    trees = toytree.mtree(text)
    assert len(trees) == 2
    assert trees[0].get_tip_labels() == ["a; b, c", "O'Brien"]
    assert toytree.tree(trees[0].write()).get_tip_labels() == trees[0].get_tip_labels()


def test_nexus_single_line_translation_and_single_tip():
    text = (
        "#NEXUS begin trees; translate 1 'a; b',2 c; tree t = (1,2); tree u = 1; end;"
    )
    trees = toytree.mtree(text)
    assert trees[0].get_tip_labels() == ["a; b", "c"]
    assert trees[1].get_tip_labels() == ["a; b"]


@pytest.mark.parametrize("labels", [("01", "1", "nan"), ("", "O'Brien", "a b")])
def test_categorical_strings_keep_exact_types_and_spellings(labels):
    tree = toytree.tree("(a,b);").set_node_data(
        "state", list(labels), metadata={"state_labels": labels}
    )
    result = toytree.tree(tree.write(features=["state"], include_metadata=True))
    assert list(result.get_node_data("state")) == list(labels)
    assert result.feature_metadata == tree.feature_metadata


def test_nonfinite_json_rejected():
    with pytest.raises(ToytreeError, match="Malformed"):
        toytree.tree("(a,b)" + envelope({"name": {"notes": {"x": float("nan")}}}) + ";")


@pytest.mark.parametrize("edge", [False, True])
def test_schema_restores_custom_internal_labels(edge):
    tree = toytree.tree("((a,b),c);").set_node_data(
        "label", {3: "01", 4: "1"}, edge=edge, metadata={"state_labels": ("01", "1")}
    )
    text = tree.write(internal_labels="label", include_metadata=True)
    result = toytree.tree(text)
    assert result[3].label == "01"
    assert result[4].label == "1"
    assert result.feature_metadata == tree.feature_metadata
    with pytest.raises(ToytreeError, match="conflicts"):
        toytree.tree(text, internal_labels="name")


def test_ordinary_apostrophe_comment_remains_literal():
    tree = toytree.tree("(a[&X=O'Brien],b);")
    assert tree[0].X == "O'Brien"


def test_nexus_tree_title_with_equals():
    tree = toytree.tree("#NEXUS begin trees; tree 'a=b' = (a,b); end;")
    assert tree.get_tip_labels() == ["a", "b"]


def test_root_only_edge_feature_and_schema_are_preserved():
    tree = toytree.tree("(a,b);").set_node_data("x", {2: 1}, edge=True)
    restored = toytree.tree(tree.write(features=["x"], include_metadata=True))
    assert restored.feature_metadata["x"] == {"association": "edge"}
    assert restored[-1].x == 1


def test_nexus_name_schema_uses_final_labels():
    tree = toytree.tree("(a,b)R;").set_node_data(
        "name", metadata={"state_labels": ("a", "b", "R")}
    )
    restored = toytree.tree(
        tree.write(internal_labels="name", include_metadata=True, nexus=True)
    )
    assert list(restored.get_node_data("name")) == ["a", "b", "R"]
    assert restored.feature_metadata == tree.feature_metadata


@pytest.mark.parametrize("container", [list, tuple])
@pytest.mark.parametrize("nexus", [False, True])
def test_v2_probability_container_type_matches_binary(container, nexus):
    """V2 typed probability rows preserve their explicitly encoded container."""
    from toytree.io.src.transport.binary import (
        deserialize_tree_binary,
        serialize_tree_binary,
    )

    tree = toytree.tree("(a:1,b:1);").set_node_data(
        "p",
        default=container([0.25, 0.75]),
        metadata={"state_labels": ["B", "A"], "type": "probabilities"},
    )
    text = tree.write(features=["p"], include_metadata=True, nexus=nexus)
    restored = toytree.tree(text)
    native = deserialize_tree_binary(serialize_tree_binary(tree))
    for expected, actual, binary in zip(tree, restored, native):
        assert type(actual.p) is type(binary.p) is container
        assert actual.p == binary.p == expected.p
    assert restored.feature_metadata == native.feature_metadata == tree.feature_metadata
    assert restored.write(features=["p"], include_metadata=True, nexus=nexus) == text


def test_v1_probability_rows_keep_legacy_tuple_normalization():
    """Old packed list values retain the version-1 probability convention."""
    schema = envelope(
        {"p": {"state_labels": ["B", "A"], "type": "probabilities"}}
    )
    restored = toytree.tree("(a:1[&p=0.25|0.75],b:1)" + schema + ";")
    assert restored[0].p == (0.25, 0.75)
    assert type(restored[0].p) is tuple
