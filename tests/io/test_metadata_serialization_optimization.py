"""Guard serialization speedups with current exact round-trip contracts."""

import math

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError


def example_tree():
    """Build duplicate-name, sparse and typed data with feature metadata."""
    tree = toytree.tree(
        "(('a a':0.1,'a a':2)inner:3,'a''b':4)root:0;", internal_labels="name"
    )
    tree = tree.set_node_data(
        "p",
        default=[0.2, 0.3, 0.5],
        metadata={"state_labels": ["C", "A", "B"], "type": "probabilities"},
    )
    tree = tree.set_node_data(
        "rate", default=0.12345678901234567, metadata={"association": "edge"}
    )
    tree[0].x = {"z": (2**100 + 1, -0.0, None), "a": "[]():;='α"}
    tree[-1].x = np.array([0.1, float("nan")])
    tree[-2].support = 95.12345678901234
    return tree


CASES = [
    {},
    {"nexus": True},
    {"internal_labels": "name"},
    {"internal_labels": None},
    {"internal_labels_formatter": "%.2f"},
    {"internal_labels_formatter": None},
    {"features_formatter": "%.2f"},
    {"features_formatter": None},
    {"dist_formatter": "%.3f"},
    {"features_delim": ":"},
    {"features_prefix": "&&NHX:", "features_delim": ":"},
    {"features_assignment": ":", "features_pack": None},
    {"features": ["p"]},
    {"features": []},
    {"features": [], "dist_formatter": None},
    {"features": ["x"], "internal_labels": "name", "nexus": True},
]


@pytest.mark.parametrize("options", CASES)
def test_current_format_is_deterministic_and_semantically_stable(options):
    """Check current formatting contracts without pinning an unreleased spelling."""
    from test_metadata_roundtrip import assert_tree

    source = example_tree()
    kwargs = {"features": ["x", "p", "rate"], "include_metadata": True, **options}
    text = source.write(**kwargs)
    parser_options = {
        {
            "features_prefix": "feature_prefix",
            "features_delim": "feature_delim",
            "features_assignment": "feature_assignment",
        }[key]: value
        for key, value in options.items()
        if key in ("features_prefix", "features_delim", "features_assignment")
    }
    parsed = toytree.tree(text, **parser_options)
    # None formatting can deliberately omit requested numeric features entirely.
    replay_kwargs = {
        **kwargs,
        "features": [f for f in kwargs["features"] if f in parsed.features],
    }
    second = toytree.tree(parsed.write(**replay_kwargs), **parser_options)
    assert_tree(second, parsed, list(parsed.features))
    assert text == source.write(**kwargs)
    assert parsed.nnodes == source.nnodes
    if all(
        kwargs.get(f, "auto") == "auto"
        for f in ("dist_formatter", "internal_labels_formatter", "features_formatter")
    ):
        selected = set(kwargs["features"])
        expected = source.remove_features(
            *(
                set(source.features)
                - {"idx", "height", "name", "dist", "support"}
                - selected
            )
        )
        if (
            kwargs.get("internal_labels", "support") != "support"
            and "support" not in selected
        ):
            for node in expected:
                node.support = math.nan
        assert_tree(parsed, expected, list(expected.features))


@pytest.mark.parametrize("formatter", ["auto", "%.2f"])
def test_invalid_original_probabilities_cannot_be_repaired_by_rounding(
    formatter, tmp_path
):
    """Reject invalid source values even when a formatter would repair them."""
    tree = example_tree()
    tree[0].p = [0.199, 0.301, 0.499]
    destination = tmp_path / "keep.nwk"
    destination.write_text("keep")
    with pytest.raises(ToytreeError, match="sum to one"):
        tree.write(
            destination,
            features=["p"],
            include_metadata=True,
            features_formatter=formatter,
        )
    assert destination.read_text() == "keep"


def test_rounding_valid_source_must_validate_emitted_probabilities(tmp_path):
    """Reject formatted probability vectors that no longer sum to one."""
    tree = example_tree()
    tree[0].p = [1 / 3, 1 / 3, 1 / 3]
    destination = tmp_path / "keep.nwk"
    destination.write_text("keep")
    with pytest.raises(ToytreeError, match="sum to one"):
        tree.write(
            destination,
            features=["p"],
            include_metadata=True,
            features_formatter="%.2f",
        )
    assert destination.read_text() == "keep"


def test_mutation_between_writes_is_revalidated():
    """Validate each write afresh, including in-place value and schema edits."""
    tree = example_tree()
    tree.write(features=["p"], include_metadata=True)
    tree[0].p = [0.1, 0.2]
    with pytest.raises(ToytreeError, match="per state label"):
        tree.write(features=["p"], include_metadata=True)
    tree[0].p = [0.2, 0.3, 0.5]
    tree._feature_metadata["p"]["state_labels"] = ("A", "A", "C")
    with pytest.raises(ToytreeError, match="unique"):
        tree.write(features=["p"], include_metadata=True)


@pytest.mark.parametrize(
    "newick",
    [
        "(a[x=1]extra,b);",
        "(a[x=1]:2[y=2]extra,b);",
        "(a[x=1][y=2][z=3],b);",
        "(a:1:2,b);",
        "(a[x=(1}],b);",
        "(a[x={1)],b);",
        "(a[x=1,b);",
        "('unclosed,b);",
        "(a[x=1]]:2,b);",
    ],
)
def test_invalid_boundaries_still_rejected(newick):
    """Keep rejecting misplaced comments, colon separators and unbalanced blocks."""
    with pytest.raises(ToytreeError):
        toytree.tree(newick)


@pytest.mark.parametrize("name", ["'a:[]'", "'a''b'", "''", "a"])
@pytest.mark.parametrize("node_meta", ["", "[&x=1]", "[&x={1,2}]", "[&x=(1,2)]"])
@pytest.mark.parametrize("edge_meta", ["", "[&rate=2]"])
def test_quoted_nested_and_node_edge_boundaries(name, node_meta, edge_meta):
    """Keep quoted labels, nesting and feature ownership independent."""
    tree = toytree.tree(
        f"({name}{node_meta}:1{edge_meta},b)R:0;", internal_labels="name"
    )
    assert tree[0].name == name.strip("'").replace("''", "'")
    assert tree[0].dist == 1
    if node_meta:
        assert hasattr(tree[0], "x") and "x" not in tree.edge_features
    if edge_meta:
        assert tree[0].rate == 2 and "rate" in tree.edge_features


def test_historical_comments_without_distance():
    """Retain the historical second-comment omission without branch lengths."""
    tree = toytree.tree("(a[&x=1][&ignored=2],b)R[&x=3][&ignored=4];")
    assert tree[0].x == 1 and tree[-1].x == 3
    assert "ignored" not in tree.features


def test_topology_scan_reuses_metadata_boundaries(monkeypatch):
    """Check comment spans are not scanned again during payload extraction."""
    from toytree.io.src.trees import newick

    calls = []
    original = newick._find_balanced_end

    def counted(*args):
        calls.append(args[1])
        return original(*args)

    monkeypatch.setattr(newick, "_find_balanced_end", counted)
    tree = toytree.tree("(a[&x=1]:2[&rate=3],b[&x=2]:4[&rate=5]);")
    assert tree[0].x == 1 and tree[1].rate == 5
    assert len(calls) == 4  # one scan per comment, no per-node rescanning


def test_token_parser_matches_general_parser():
    """Compare accepted fields and errors across 4,680 generated payloads."""
    from itertools import product

    from toytree.io.src.trees.newick import _node_str_to_data, _node_tokens_to_data

    choices = ["a", "'a:[]'", ":", "1", "[&x=1]", "[&x={1,2}]", "{x}", "'a''b'"]
    for length in range(1, 5):
        for tokens in product(choices, repeat=length):
            # The topology walker groups quotes/comments, otherwise characters.
            tokens = [
                part
                for token in tokens
                for part in ([token] if token[0] in "'[{" else list(token))
            ]
            try:
                expected = _node_str_to_data("".join(tokens))
            except ToytreeError:
                with pytest.raises(ToytreeError):
                    _node_tokens_to_data(tokens)
            else:
                assert _node_tokens_to_data(tokens) == expected


@pytest.mark.parametrize(
    "options,expected_calls",
    [
        ({}, 0),
        ({"nexus": True}, 0),
        ({"internal_labels": "name"}, 0),
        ({"features_formatter": "%.2f"}, 1),
        ({"features_formatter": None}, 1),
        ({"dist_formatter": None, "features": ["x"]}, 1),
        ({"features_delim": ":"}, 1),
        ({"features_prefix": "&&NHX:"}, 1),
        ({"internal_labels": "rate"}, 1),
    ],
)
def test_default_writer_avoids_tree_reconstruction(
    options, expected_calls, monkeypatch
):
    """Avoid parser calls only for the closed, lossless default path."""
    from toytree.io.src.trees import newick

    tree = example_tree()
    original = newick.parse_newick_string
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(newick, "parse_newick_string", counted)
    tree.write(**{"features": ["p", "rate", "x"], "include_metadata": True, **options})
    assert len(calls) == expected_calls


def test_normalization_cannot_invalidate_probabilities(tmp_path):
    """A masked ndarray validates before normalization but encodes nulls."""
    tree = example_tree()
    tree[0].p = np.ma.array([0.2, 0.3, 0.5], mask=[True, False, False])
    destination = tmp_path / "keep.nwk"
    destination.write_text("keep")
    with pytest.raises(ToytreeError, match="finite nonnegative"):
        tree.write(destination, features=["p"], include_metadata=True)
    assert destination.read_text() == "keep"


@pytest.mark.parametrize("normalize,expected_calls", [(False, 1), (True, 2)])
def test_only_changed_interpretations_need_second_validation(
    normalize, expected_calls, monkeypatch
):
    """Reuse native validation but revalidate values changed by normalization."""
    from toytree.data._src.metadata import validation

    tree = example_tree()
    if normalize:
        tree[0].p = np.array(tree[0].p)
    original = validation.validate_feature_values
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(validation, "validate_feature_values", counted)
    text = tree.write(features=["p"], include_metadata=True)
    assert len(calls) == expected_calls
    assert toytree.tree(text)[0].p == [0.2, 0.3, 0.5]


def test_unusual_feature_names_retain_parser_audit(monkeypatch):
    """Use the full parser audit for feature names outside the fast grammar."""
    from toytree.io.src.trees import newick

    tree = example_tree()
    setattr(tree[0], "rate.mean", 2)
    original = newick.parse_newick_string
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(newick, "parse_newick_string", counted)
    text = tree.write(features=["rate.mean"], include_metadata=True)
    assert calls == [1]
    assert getattr(toytree.tree(text)[0], "rate.mean") == 2
