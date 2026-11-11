"""Compact v2 output retains exact built-ins, scientific metadata, and types."""

import base64
import json
import math
import struct
import subprocess
import sys

import pytest
from test_metadata_roundtrip import assert_tree, assert_value

import toytree
from toytree.io.src.trees._values import encode


@pytest.mark.parametrize("nexus", [False, True])
def test_default_tree_has_no_redundant_comments(nexus):
    """Default names and missing support require only the tree-wide envelope."""
    tree = toytree.tree("((r3:1,r2:1):1,(r1:1,(r0:1,r4:1):1):1):0;")
    text = tree.write(include_metadata=True, nexus=nexus)
    assert "[&name=" not in text and "[&support=" not in text and "TT2_" not in text
    assert "metadata_v2=" in text
    assert_tree(toytree.tree(text), tree, [])
    assert len(tree.write(include_metadata=True)) == 149


@pytest.mark.parametrize(
    "name",
    [
        "",
        "001",
        "1e5",
        "nan",
        "TT2_abcd",
        "α",
        "'quoted'",
        "''",
        "a'b",
        "space name",
        "a[b];c:d,(e)",
        "line\nbreak",
        "a\tb",
        "a{value}",
    ],
)
@pytest.mark.parametrize("internal_labels", ["name", "support", None])
def test_names_remain_exact_in_labels_or_comments(name, internal_labels):
    """Quoted, empty and numeric names survive literal labels and fallback comments."""
    tree = toytree.tree("((a,b),c);").set_node_data("name", default=name)
    tree[-2].support = 95.5
    text = tree.write(
        include_metadata=True, internal_labels=internal_labels, features=["support"]
    )
    assert_tree(toytree.tree(text), tree, [])
    assert (
        toytree.tree(text).write(
            include_metadata=True, internal_labels=internal_labels, features=["support"]
        )
        == text
    )
    if internal_labels == "name" or not name:
        assert "[&name=" not in text
    else:
        # Only internal names need a separate comment in these modes.
        assert text.count("[&name=") == tree.nnodes - tree.ntips


def test_simultaneous_internal_names_and_support():
    """One internal label slot cannot carry both a clade name and its support."""
    tree = toytree.tree("((a,b)Clade,c)Root;", internal_labels="name")
    tree[-2].support, tree[-1].support = 95.25, 99.5
    text = tree.write(include_metadata=True)
    assert ")95.25[&name=Clade]" in text
    assert ")99.5[&name=Root]" in text
    assert "[&support=" not in text
    assert_tree(toytree.tree(text), tree, [])
    named = tree.write(
        include_metadata=True, internal_labels="name", features=["support"]
    )
    assert "[&name=" not in named
    assert "[&support=95.25]" in named and "[&support=99.5]" in named
    assert_tree(toytree.tree(named), tree, [])


@pytest.mark.parametrize("value", [0.0, -0.0, 95.5, math.inf, -math.inf])
@pytest.mark.parametrize("node_index", [0, 3, 4])
def test_support_annotation_positions_and_nonfinite_values(value, node_index):
    """Keep terminal/nonfinite support comments; use labels for finite internals."""
    tree = toytree.tree("((a,b),c);")
    tree[node_index].support = value
    text = tree.write(include_metadata=True)
    necessary = node_index < tree.ntips or not math.isfinite(value)
    assert ("[&support=" in text) == necessary
    assert_tree(toytree.tree(text), tree, [])


@pytest.mark.parametrize("internal_labels", ["name", None, "score"])
def test_support_with_alternate_internal_labels(internal_labels):
    """Selected support needs comments when the label slot has another meaning."""
    tree = toytree.tree("((a,b)Clade,c)Root;", internal_labels="name")
    tree[-2].support, tree[-1].support = 75.5, 90.5
    tree = tree.set_node_data("score", {3: 123, 4: 456})
    text = tree.write(
        include_metadata=True,
        internal_labels=internal_labels,
        features=["support", "score"],
    )
    assert "[&support=75.5]" in text and "[&support=90.5]" in text
    assert_tree(toytree.tree(text), tree, ["score"])


@pytest.mark.parametrize(
    "label_format,feature_format,expected,comment",
    [
        ("%.0f", "auto", 95.125, True),
        ("auto", "%.0f", 95.0, True),
        ("%.1f", "%.1f", 95.1, False),
        (None, "auto", 95.125, True),
        ("auto", None, 95.125, False),
    ],
)
def test_independent_formatters_preserve_comment_precedence(
    label_format,
    feature_format,
    expected,
    comment,
):
    """A feature comment remains authoritative when its value differs from a label."""
    tree = toytree.tree("((a,b),c);")
    tree[-2].support = 95.125
    text = tree.write(
        include_metadata=True,
        features=["support"],
        internal_labels_formatter=label_format,
        features_formatter=feature_format,
    )
    assert ("[&support=" in text) == comment
    assert_value(toytree.tree(text)[-2].support, expected)
    assert toytree.tree(text)[-2].name == ""


def test_signed_zero_difference_keeps_comment():
    """Equal numeric zeros with different signs are not interchangeable."""
    tree = toytree.tree("(a,b);")
    tree[-1].support = -0.0
    # Integer label formatting loses the sign, but the feature formatter does
    # not. The comment must override that apparently equal ordinary label.
    text = tree.write(
        include_metadata=True, features=["support"], internal_labels_formatter="%d"
    )
    assert "[&support=-0.0]" in text
    assert_value(toytree.tree(text)[-1].support, -0.0)
    assert struct.pack(">d", toytree.tree(text)[-1].support) != struct.pack(">d", 0.0)


@pytest.mark.parametrize(
    "value,readable",
    [
        ("forest", True),
        ("Homo_sapiens", True),
        ("1A", True),
        ("α", True),
        ("a-b.c", True),
        ("True", True),
        ("null", True),
        ("001", False),
        ("1.0", False),
        ("nan", False),
        ("Infinity", False),
        ("TT2_abcd", False),
        ("", False),
        ("a,b", False),
        ("a=b", False),
        ("a\nb", False),
        ("'abc'", False),
        ("a|b", False),
        (True, False),
        (123, False),
        (None, False),
        ([1, 2], False),
        ((1, 2), False),
    ],
)
def test_readable_values_and_typed_exceptions(value, readable):
    """Only values that survive the v2 metadata parser unchanged are readable."""
    tree = toytree.tree("(a,b);")
    tree[0].x = value
    text = tree.write(include_metadata=True, features=["x"])
    assert ("[&x=TT2_" not in text) == readable
    assert_tree(toytree.tree(text), tree, ["x"])


def test_default_only_builtin_metadata_is_retained():
    """Omitting comments cannot discard notes or interpretation on default values."""
    tree = toytree.tree("(a,b);")
    tree = tree.set_node_data(
        "support", metadata={"association": "edge", "notes": {"method": "bootstrap"}}
    )
    tree = tree.set_node_data("name", metadata={"notes": {"source": "taxa"}})
    text = tree.write(include_metadata=True)
    assert "[&support=" not in text and "[&name=" not in text
    assert_tree(toytree.tree(text), tree, [])


@pytest.mark.parametrize(
    "delim,assignment,value",
    [
        (":", "=", "forest"),
        ("o", "=", "forest"),
        (",", ":", "a-b"),
        (",", "-", "a-b"),
        (".", "=", "a.b"),
    ],
)
def test_custom_syntax_string_fallback(delim, assignment, value):
    """Custom delimiters trigger encoding when a readable value would conflict."""
    tree = toytree.tree("(a,b);")
    tree[0].x = value
    text = tree.write(
        include_metadata=True,
        features=["x"],
        features_delim=delim,
        features_assignment=assignment,
    )
    result = toytree.tree(text, feature_delim=delim, feature_assignment=assignment)
    assert_tree(result, tree, ["x"])
    if delim in value or assignment in value:
        assert "x" + assignment + "TT2_" in text


def test_explicit_comment_values_override_label_values():
    """Explicit name/support values override raw Newick labels."""
    schema = {"features": {}, "internal_labels": "support", "typed_values": True}
    envelope = base64.urlsafe_b64encode(json.dumps(schema).encode()).decode()
    # Explicit typed overrides, including empty names and NaN support.
    text = (
        f"(a[&name={encode('r3')}]:1,"
        f"b:1)99[&name={encode('')}]:0"
        f"[&support={encode(math.nan)}]"
        f"[&&TOYTREE:metadata_v2={envelope}];"
    )
    tree = toytree.tree(text)
    assert tree[0].name == "r3" and tree[-1].name == ""
    assert math.isnan(tree[-1].support)
    assert_tree(toytree.tree(tree.write(include_metadata=True)), tree, [])


def test_cli_default_is_compact_and_parseable():
    """Random-tree pipelines emit compact metadata-containing Newick by default."""
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "toytree.cli.main",
            "rtree",
            "random-topology",
            "-n",
            "5",
            "--seed",
            "123",
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert "TT2_" not in proc.stdout and "[&name=" not in proc.stdout
    assert toytree.tree(proc.stdout).ntips == 5


def test_encoder_reserves_typed_prefix_and_container_order():
    """Literal transport-looking strings and nested maps still use typed data."""
    assert encode("TT2_123").startswith("TT2_")
    tree = toytree.tree("(a,b);")
    tree[0].x = {"z": ("001", -0.0), "a": [None, 2**100 + 1]}
    first = tree.write(include_metadata=True, features=["x"])
    result = toytree.tree(first)
    assert_tree(result, tree, ["x"])
    assert result.write(include_metadata=True, features=["x"]) == first


@pytest.mark.parametrize("name", ["", "001", "'a'", "a b", "nan"])
@pytest.mark.parametrize("support", [math.nan, 88.5, -0.0])
def test_single_node_root_stem_and_support(name, support):
    """A one-node tree uses a tip-name label; its support still needs a comment."""
    tree = toytree.tree("a;")
    tree[0].name, tree[0].support, tree[0]._dist = name, support, -0.0
    text = tree.write(include_metadata=True)
    assert "[&name=" not in text
    assert ("[&support=" in text) == (not math.isnan(support))
    assert_tree(toytree.tree(text), tree, [])


def test_custom_label_suffix_keeps_names():
    """Curly label suffixes still require exact original-name annotations."""
    tree = toytree.tree("((a,b)Clade,c)Root;", internal_labels="name")
    tree = tree.set_node_data("state", default="A")
    tree[-2].support = 95.0
    text = tree.write(
        include_metadata=True, features=["state"], write_single_feature="state"
    )
    assert "[&name=" in text
    assert_tree(toytree.tree(text), tree, ["state"])


def test_selected_features_and_builtin_defaults_do_not_expand_export():
    """Compact serialization still respects explicit feature selection."""
    tree = toytree.tree("((a,b),c);")
    tree[0].x, tree[0].excluded = "forest", 17
    tree[-2].support = 95.0
    text = tree.write(include_metadata=True, features=["x"], internal_labels="name")
    restored = toytree.tree(text)
    assert restored[0].x == "forest"
    assert "excluded" not in restored.features
    assert math.isnan(restored[-2].support)  # not selected for this export


def test_omitted_default_annotations_still_validate_original_metadata(tmp_path):
    """Invalid metadata cannot escape validation because its comment is omitted."""
    tree = toytree.tree("(a,b);")
    tree._feature_metadata["support"] = {"association": "node"}
    dest = tmp_path / "keep.nwk"
    dest.write_text("keep")
    with pytest.raises(toytree.utils.ToytreeError, match="edges"):
        tree.write(dest, include_metadata=True)
    assert dest.read_text() == "keep"


@pytest.mark.parametrize("nexus", [False, True])
@pytest.mark.parametrize("internal_labels", ["support", "name", None])
def test_represented_builtins_never_reach_value_serializer(
    monkeypatch, nexus, internal_labels
):
    """Label/default values bypass encoding while retaining their schemas."""
    from toytree.io.src.trees import writer

    tree = toytree.tree("(('001','a''b'),c);")
    if internal_labels == "support":
        tree[-2].support, tree[-1].support = 95.125, -0.0
    tree = tree.set_node_data("name", metadata={"notes": {"source": "taxa"}})
    tree = tree.set_node_data("support", metadata={"notes": {"source": "test"}})

    def unexpected(*args):
        pytest.fail(f"Redundant builtin reached the value serializer: {args[0]}")

    monkeypatch.setattr(writer, "_serialize_feature_value", unexpected)
    text = tree.write(
        include_metadata=True,
        internal_labels=internal_labels,
        features=["support"],
        nexus=nexus,
    )
    assert_tree(toytree.tree(text), tree, [])


def test_necessary_builtins_still_reach_value_serializer(monkeypatch):
    """Terminal support, infinities and simultaneous internal names need encoding."""
    from toytree.io.src.trees import writer

    tree = toytree.tree("((a,b)Clade,c)Root;", internal_labels="name")
    tree[0].support, tree[-2].support, tree[-1].support = 0.5, math.inf, -math.inf
    original = writer._serialize_feature_value
    calls = []

    def counted(feature, value, config):
        calls.append((feature, value))
        return original(feature, value, config)

    monkeypatch.setattr(writer, "_serialize_feature_value", counted)
    text = tree.write(include_metadata=True)
    assert calls == [
        ("support", 0.5),
        ("name", "Clade"),
        ("support", math.inf),
        ("name", "Root"),
        ("support", -math.inf),
    ]
    assert_tree(toytree.tree(text), tree, [])


@pytest.mark.parametrize("feature", ["name", "support"])
def test_early_omission_does_not_hide_invalid_retained_values(feature, tmp_path):
    """Source schema validation still sees values represented without comments."""
    tree = toytree.tree("(a,b);")
    if feature == "name":
        metadata = {"state_labels": ("a", "b"), "type": "categorical"}
    else:
        tree[-1].support = 0.5
        metadata = {
            "association": "edge",
            "state_labels": (0, 1),
            "type": "categorical",
        }
    tree._feature_metadata[feature] = metadata
    path = tmp_path / "keep.nwk"
    path.write_text("keep")
    with pytest.raises(toytree.utils.ToytreeError):
        tree.write(path, include_metadata=True)
    assert path.read_text() == "keep"


@pytest.mark.parametrize("explicit_support", [False, True])
def test_none_formatter_does_not_export_omitted_support_schema(explicit_support):
    """Numeric omission must still exclude the feature from the schema envelope."""
    tree = toytree.tree("(a,b);")
    tree = tree.set_node_data("support", metadata={"notes": {"source": "test"}})
    options = (
        {"features": ["support"], "features_formatter": None}
        if explicit_support
        else {"internal_labels_formatter": None}
    )
    text = tree.write(include_metadata=True, **options)
    result = toytree.tree(text)
    assert "support" not in result.feature_metadata
    assert all(math.isnan(node.support) for node in result)


@pytest.mark.parametrize("feature", ["name", "support"])
def test_non_native_builtin_values_cannot_bypass_codec(feature, tmp_path):
    """Skipping safe builtins must not accept unsupported scalar subclasses."""

    class CustomName(str):
        pass

    class CustomSupport(float):
        pass

    tree = toytree.tree("(a,b);")
    if feature == "name":
        tree[0]._name = CustomName("a")
    else:
        tree[-1]._support = CustomSupport(95.0)
    path = tmp_path / "keep.nwk"
    path.write_text("keep")
    with pytest.raises(toytree.utils.ToytreeError, match="Unsupported text metadata"):
        tree.write(path, include_metadata=True)
    assert path.read_text() == "keep"


@pytest.mark.parametrize("node_index", [0, 2])
@pytest.mark.parametrize("internal_labels", ["name", "support", None])
def test_invalid_utf8_names_fail_before_destination_modification(
    node_index, internal_labels, tmp_path
):
    """Literal labels must retain the codec's pre-publication UTF-8 validation."""
    tree = toytree.tree("(a,b);")
    tree[node_index].name = "bad\ud800name"
    path = tmp_path / "keep.nwk"
    path.write_text("keep")
    with pytest.raises(UnicodeEncodeError):
        tree.write(path, include_metadata=True, internal_labels=internal_labels)
    assert path.read_text() == "keep"
