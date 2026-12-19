"""Exact public write/parse contracts, including deterministic adversarial floats."""

import math
import random
import struct

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.io.src.trees._values import decode, pack, unpack


def assert_value(actual, expected):
    """Compare normalized values using exact types and float bits."""
    expected = unpack(pack(expected))
    assert type(actual) is type(expected), (actual, expected)
    if isinstance(expected, float):
        if math.isnan(expected):
            assert math.isnan(actual)
        else:
            assert struct.pack(">d", actual) == struct.pack(">d", expected)
    elif isinstance(expected, (tuple, list)):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            assert_value(a, b)
    elif isinstance(expected, dict):
        assert list(actual) == list(expected)
        for key in actual:
            assert_value(actual[key], expected[key])
    else:
        assert actual == expected


def assert_tree(actual, expected, features):
    """Compare ordered tree structure, values, and feature metadata."""

    def walk(a, b):
        assert len(a.children) == len(b.children)
        for key in ["name", "dist", "support", *features]:
            assert hasattr(a, key) == hasattr(b, key)
            if hasattr(b, key):
                assert_value(getattr(a, key), getattr(b, key))
        for ac, bc in zip(a.children, b.children):
            walk(ac, bc)

    walk(actual.treenode, expected.treenode)
    assert actual.feature_metadata == expected.feature_metadata


VALUES = [
    None,
    True,
    False,
    0,
    2**100 + 1,
    0.1,
    -0.0,
    float("nan"),
    float("inf"),
    -float("inf"),
    "",
    "001",
    "nan",
    "TT2_abcd",
    "α [a];,'|=\n",
    [],
    (),
    {},
    [0.2, float("nan"), None, 0.8],
    {"z": (1, [False, None]), "a": ""},
    np.array([1.0, float("nan")]),
    np.int64(7),
    pd.NA,
]


@pytest.mark.parametrize("value", VALUES)
@pytest.mark.parametrize("nexus", [False, True])
def test_types_sparse_features_and_repeated_cycles(value, nexus, tmp_path):
    """Check types sparse features and repeated cycles."""
    tree = toytree.tree(
        "(('a a':0.1,'a a':2)inner:3,c:4)root:1.2;", internal_labels="name"
    )
    tree[0].trait = value
    tree[-1].trait = value
    tree[-2].support = 0.12345678901234566
    text = tree.write(features=["trait"], include_metadata=True, nexus=nexus)
    restored = toytree.tree(text)
    assert_tree(restored, tree, ["trait"])
    again = restored.write(features=["trait"], include_metadata=True, nexus=nexus)
    assert again == text
    path = tmp_path / "tree.nwk"
    tree.write(path, features=["trait"], include_metadata=True, nexus=nexus)
    assert_tree(toytree.tree(path), tree, ["trait"])


@pytest.mark.parametrize(
    "newick", ["a;", "(a,b,c);", "((a,b),(c,d));", "(a,(b,(c,d)));", "('',b)R;"]
)
@pytest.mark.parametrize("nexus", [False, True])
def test_structures_multitree_and_root_features(newick, nexus):
    """Check structures multitree and root features."""
    tree = toytree.tree(newick, internal_labels="name")
    tree = tree.set_node_data("x", {tree.nnodes - 1: (True, None)}, edge=True)
    for stem in [0.0, -0.0, 1.2345678901234567]:
        tree.treenode._dist = stem
        restored = toytree.mtree(
            toytree.mtree([tree, tree]).write(
                features=["x"], include_metadata=True, nexus=nexus
            )
        )
        for result in restored:
            assert_tree(result, tree, ["x"])


def test_exact_float_corpus_in_all_positions():
    """Check exact float corpus in all positions."""
    rng = random.Random(23981)
    values = [0.0, -0.0, 0.1, math.nextafter(1.0, 2.0), 5e-324, 1.7976931348623157e308]
    values += [
        struct.unpack(">d", rng.getrandbits(64).to_bytes(8, "big"))[0]
        for _ in range(1024)
    ]
    for exponent in [-1074, -1022, -1021, -100, -1, 0, 1, 52, 53, 100, 1023]:
        boundary = math.ldexp(1.0, exponent)
        values.extend(
            [
                boundary,
                math.nextafter(boundary, 0.0),
                math.nextafter(boundary, math.inf),
            ]
        )
    tree = toytree.tree("(a,b);")
    for value in values:
        if not math.isfinite(value):
            continue
        tree[0]._dist = abs(value)
        tree[-1]._dist = abs(value)
        tree[-1]._support = value
        tree[1].x = value
        tree[0].x = [value, (value,)]
        restored = toytree.tree(tree.write(features=["x"], include_metadata=True))
        assert_tree(restored, tree, ["x"])
        plain = toytree.tree(tree.write())
        assert_value(plain[0].dist, tree[0].dist)


def test_automatic_readability_and_explicit_rounding():
    """Check automatic readability and explicit rounding."""
    tree = toytree.tree("(a:0.1,b:1.23456789);")
    assert "a:0.1" in tree.write()
    restored = toytree.tree(tree.write(dist_formatter="%.3f", include_metadata=True))
    assert restored[1].dist == 1.235
    assert ":" not in tree.write(dist_formatter=None, internal_labels=None)


@pytest.mark.parametrize(
    "delim,assign,pack_token", [(",", "=", "|"), (":", "=", "|"), (",", ":", None)]
)
def test_custom_delimiters(delim, assign, pack_token):
    """Check custom delimiters."""
    tree = toytree.tree("(a,b);")
    tree[0].x = [None, "a|b:c,d=e", True]
    text = tree.write(
        features=["x"],
        include_metadata=True,
        features_delim=delim,
        features_assignment=assign,
        features_pack=pack_token,
    )
    result = toytree.tree(
        text, feature_delim=delim, feature_assignment=assign, feature_unpack=pack_token
    )
    assert_tree(result, tree, ["x"])


@pytest.mark.parametrize("value", [object(), {1: "bad"}, {1, 2}, b"bad"])
def test_invalid_values_do_not_overwrite(value, tmp_path):
    """Check invalid values do not overwrite."""
    path = tmp_path / "tree.nwk"
    path.write_text("keep")
    tree = toytree.tree("(a,b);")
    tree[0].x = value
    with pytest.raises(toytree.utils.ToytreeError):
        tree.write(path, features=["x"], include_metadata=True)
    assert path.read_text() == "keep"


@pytest.mark.parametrize(
    "value",
    [
        "TT2_bad",
        "TT2_" + b'["unknown",1]'.hex(),
        "TT2_" + b'["dict",[["x",["null"]],["x",["null"]]]]'.hex(),
    ],
)
def test_bad_typed_values(value):
    """Check bad typed values."""
    with pytest.raises(toytree.utils.ToytreeError):
        decode(value)


def test_formatter_omission_preserves_remaining_labels():
    """Omitting lengths does not accidentally erase selected internal support."""
    source = toytree.tree("((a,b)90,c)100;")
    source = source.set_node_data("x", default=1.0, metadata={"notes": {"units": "m"}})
    restored = toytree.tree(source.write(include_metadata=True, dist_formatter=None))
    assert restored[-2].support == 90.0
    assert restored[-1].support == 100.0
    restored = toytree.tree(
        source.write(include_metadata=True, features=["x"], features_formatter=None)
    )
    assert "x" not in restored.features
    assert "x" not in restored.feature_metadata
    restored = toytree.tree(
        source.write(include_metadata=True, internal_labels_formatter=None)
    )
    assert math.isnan(restored[-2].support)


def test_custom_internal_feature_and_explicit_feature_formatters():
    """Internal labels and independently selected data retain their own formatters."""
    source = toytree.tree("((a,b)Inner,c)Root;", internal_labels="name")
    source = source.set_node_data("label", {3: 1.2345678901234567, 4: 2.3})
    text = source.write(include_metadata=True, internal_labels="label")
    assert_tree(toytree.tree(text), source, ["label"])
    source[-2].support = 91.23456789
    restored = toytree.tree(
        source.write(
            include_metadata=True,
            features=["support"],
            internal_labels_formatter="%.0f",
            features_formatter="auto",
        )
    )
    assert restored[-2].support == source[-2].support
    with pytest.raises(toytree.utils.ToytreeError, match="conflicts"):
        toytree.tree(text, internal_labels="name")


def test_fixed_v1_fixture_and_ordinary_token_literal():
    """Legacy records decode without interpreting v2 tokens as data encodings."""
    import base64

    payload = (
        b'{"features":{"x":{"association":"edge","notes":{"units":"m"}}},'
        b'"internal_labels":"support"}'
    )
    text = (
        "(a:0.1[&x=1],b:2)[&&TOYTREE:metadata_v1="
        + base64.urlsafe_b64encode(payload).decode()
        + "];"
    )
    result = toytree.tree(text)
    assert result[0].x == 1.0
    assert result.feature_metadata["x"]["notes"] == {"units": "m"}
    assert "x" in result.edge_features
    assert toytree.tree("(a[&x=TT2_123],b);")[0].x == "TT2_123"


def test_numpy_normalization_and_multitree_metadata_independence():
    """Normalize arrays without dropping entries or sharing feature schemas."""
    first = toytree.tree("(a,b);").set_node_data(
        "x", default=1, metadata={"notes": {"source": "first"}}
    )
    first[0].x = np.array([[1.0, float("nan")], [2.0, 3.0]])
    second = first.copy().set_node_data("x", metadata={"notes": {"source": "second"}})
    restored = toytree.mtree(
        toytree.mtree([first, second]).write(
            features=["x"], include_metadata=True, nexus=True
        )
    )
    assert_tree(restored[0], first, ["x"])
    assert_tree(restored[1], second, ["x"])


@pytest.mark.parametrize(
    "payload",
    [
        b'{"features":{},"features":{},"typed_values":true}',
        b'{"features":{},"typed_values":false}',
        b'{"features":{},"typed_values":true,"unknown":1}',
        b'{"features":{},"typed_values":true,"internal_labels":17}',
    ],
)
def test_malformed_v2_envelopes(payload):
    """Reject malformed envelopes before constructing a misleading tree."""
    import base64

    text = (
        "(a,b)[&&TOYTREE:metadata_v2="
        + base64.urlsafe_b64encode(payload).decode()
        + "];"
    )
    with pytest.raises(toytree.utils.ToytreeError):
        toytree.tree(text)


def test_explicit_integer_formatting_and_large_integer_auto():
    """Integer formatting is explicit; automatic output never uses a float detour."""
    source = toytree.tree("(a,b);")
    source[0].x = 2**100 + 1
    restored = toytree.tree(source.write(features=["x"], include_metadata=True))
    assert restored[0].x == source[0].x
    assert type(restored[0].x) is int
    source[0].x = 12345
    restored = toytree.tree(
        source.write(features=["x"], include_metadata=True, features_formatter="%.2g")
    )
    assert restored[0].x == 12000
    assert type(restored[0].x) is int


@pytest.mark.parametrize("method", ["hidden-ctmc", "threshold"])
@pytest.mark.parametrize("integer_labels", [False, True])
@pytest.mark.parametrize("inplace", [False, True])
@pytest.mark.parametrize("nexus", [False, True])
def test_pcm_posterior_metadata_roundtrips(
    tmp_path, method, integer_labels, inplace, nexus
):
    """Public PCM outputs retain exact values, label order and notes over cycles."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    labels = (9, 2, 7) if integer_labels else ("01", "1", "absent;|β")
    labels = labels[:2] if method == "hidden-ctmc" else labels
    tree.set_node_data(
        "trait", {0: labels[0], 1: labels[-1], 2: labels[0]},
        metadata={"state_labels": labels}, inplace=True,
    )
    if method == "hidden-ctmc":
        hidden = ("slow;|β", "fast")
        result = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            "trait", 2, model="ARD", hidden_model="ARD",
            state_labels=labels, hidden_names=hidden,
            fixed_rates=np.array([
                [0, .3, .2, 0], [.1, 0, 0, .8],
                [.4, 0, 0, .3], [0, .9, .1, 0],
            ]),
            inplace=inplace,
        )
        expected_notes = {
            "compound_states": [
                [state, regime] for state in labels for regime in hidden
            ],
        }
        notes_feature = "trait_joint_posterior"
    else:
        result = tree.pcm.infer_ancestral_states_discrete_threshold(
            "trait", 3, state_labels=labels, thresholds=[0, 1],
            nchains=2, nsteps=40, burnin=10, seed=8, inplace=inplace,
        )
        expected_notes = {"component_labels": list(labels)}
        notes_feature = "trait_anc_mcse"
    if not inplace:
        assert all(feature not in tree.features for feature in result["data"])
        tree.set_node_data_from_dataframe(result["data"], inplace=True)
    assert tree.feature_metadata[notes_feature]["notes"] == expected_notes
    returned_metadata = result["data"].attrs["feature_metadata"]
    assert returned_metadata[notes_feature]["notes"] == expected_notes
    assert tree.feature_metadata["trait_anc_posterior"]["state_labels"] == labels
    for column in result["data"]:
        for idx, expected in result["data"][column].items():
            assert pack(getattr(tree[idx], column)) == pack(expected)
    # Duplicate and empty names cannot hide an index/order mismatch.
    tree.set_node_data(
        "name", {i: "duplicate" if i % 2 else "" for i in range(tree.nnodes)},
        inplace=True,
    )
    features = sorted(set(tree.features) - {"idx", "height"})
    path = tmp_path / ("posterior.nex" if nexus else "posterior.nwk")
    for cycle in range(2):
        text = tree.write(features=features, include_metadata=True, nexus=nexus)
        tree.write(path, features=features, include_metadata=True, nexus=nexus)
        assert path.read_text() == text
        for parsed in (toytree.tree(text), toytree.tree(path), toytree.mtree(text)[0]):
            assert_tree(parsed, tree, features)
            rewritten = parsed.write(
                features=features, include_metadata=True, nexus=nexus,
            )
            assert rewritten == text
        tree = toytree.tree(path)
