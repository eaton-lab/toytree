"""Conjunctive labels agree with independent descendant-tip enumeration."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError


def infer(tree, data="X", **kwargs):
    """Call the bound public reconstruction API."""
    return tree.pcm.infer_ancestral_states_discrete_conjunctive(data, **kwargs)


def test_unanimous_mixed_missing_and_internal_observations():
    """Keep only unanimous tip evidence, without changing input states."""
    tree = toytree.tree("(((a,b),c),(d,e));")
    tree.set_node_data("X", {"a": "A", "b": "A", "c": "B", "d": "A"}, inplace=True)
    tree.set_node_data("X", {tree.treenode.idx: "A"}, inplace=True)
    result = infer(tree)
    frame = result["data"]
    assert result["model_fit"] is None
    assert frame["X_anc"].tolist() == ["A", "A", "B", "A", None, "A", None, None, None]
    assert frame["X_anc"].dtype == object
    assert "X_anc" not in tree.features
    infer(tree, inplace=True)
    assert [node.X_anc for node in tree] == frame["X_anc"].tolist()
    assert tree.treenode.X == "A"
    assert tree.feature_metadata["X_anc"] == {
        "association": "node",
        "type": "categorical",
        "state_labels": ("A", "B"),
    }


@pytest.mark.parametrize(
    "newick", ["a;", "(a,b,c);", "((a,b,c),(d,e));", "((((a,b),c),d),e);"]
)
def test_against_descendant_enumeration(newick):
    """Compare independent tip enumeration across tree shapes and missingness."""
    tree = toytree.tree(newick)
    rng = np.random.default_rng(31)
    for _ in range(20):
        states = [None if v == 2 else int(v) for v in rng.integers(0, 3, tree.ntips)]
        data = pd.Series(states, dtype=object, name="X")
        result = infer(tree, data, state_labels=(1, 0))["data"]["X_anc"].tolist()
        expected = []
        for node in tree:
            desc = [states[tip.idx] for tip in node.iter_leaves()]
            expected.append(
                desc[0] if None not in desc and len(set(desc)) == 1 else None
            )
        assert result == expected
        assert all(value is None or type(value) is int for value in result)


@pytest.mark.parametrize(
    "states", [["001", "001", "002"], [2**60 + 1, 2**60 + 1, 2**60 + 2]]
)
def test_metadata_order_types_and_newick_json_roundtrip(states):
    """Preserve exact labels and scientific metadata across portable transports."""
    from toytree.data._src.interchange import export_record, import_record

    tree = toytree.tree("((a,b),c);")
    labels = tuple(reversed(list(dict.fromkeys(states))))
    tree.set_node_data(
        "X",
        dict(enumerate(states)),
        metadata={"type": "categorical", "state_labels": labels},
        inplace=True,
    )
    infer(tree, inplace=True)
    expected = [node.X_anc for node in tree]
    restored = toytree.tree(tree.write(features=["X", "X_anc"], include_metadata=True))
    assert [node.X_anc for node in restored] == expected
    assert restored.feature_metadata["X_anc"]["state_labels"] == labels
    assert type(restored[0].X_anc) is type(states[0])
    record = export_record(tree, list(tree), ["X_anc"])
    loaded = import_record(toytree.tree("((a,b),c);"), record)
    assert [node.X_anc for node in loaded] == expected


def test_series_alignment_categories_and_duplicate_names():
    """Align identities and retain unobserved pandas categories."""
    tree = toytree.tree("((a,a),b);")
    series = pd.Series(
        pd.Categorical(["A", "B", "A"], categories=["B", "A", "C"]),
        index=[1, 2, 0],
        name="X",
    )
    result = infer(tree, series)
    assert result["data"]["X_anc"].tolist() == ["A", "A", "B", "A", None]
    assert result["data"].attrs["feature_metadata"]["X_anc"]["state_labels"] == (
        "B",
        "A",
        "C",
    )
    with pytest.raises(ToytreeError, match="ambiguous"):
        infer(tree, pd.Series({"a": "A"}))
    with pytest.raises(ToytreeError, match="unique"):
        infer(tree, pd.Series(["A", "B"], index=[0, 0]))
    with pytest.raises(ToytreeError, match="Unknown"):
        infer(tree, pd.Series({"unknown": "A"}))


@pytest.mark.parametrize(
    "bad", [True, np.bool_(False), 0.25, float("inf"), [0, 1], {"x": 1}]
)
def test_invalid_states_fail_before_inplace_edit(bad):
    """Reject noncategorical observations without modifying output features."""
    tree = toytree.tree("(a,b);")
    with pytest.raises(ToytreeError):
        infer(tree, pd.Series([bad, "A"], dtype=object), inplace=True)
    assert "trait_anc" not in tree.features


def test_missing_states_and_label_validation():
    """Require a declared state space when all observations are missing."""
    tree = toytree.tree("(a,b);")
    with pytest.raises(ToytreeError, match="all-missing"):
        infer(tree, pd.Series([None, pd.NA], dtype=object))
    result = infer(tree, pd.Series([None, pd.NA], dtype=object), state_labels=[0, 1])
    assert result["data"]["trait_anc"].tolist() == [None] * 3
    # Pandas promotes integer states with missing entries to float.
    result = infer(tree, pd.Series([1, np.nan]))
    assert result["data"]["trait_anc"].tolist() == [1, None, None]
    assert type(result["data"]["trait_anc"].iloc[0]) is int
    for labels in [("A", "A"), "AB", (1, "A"), (True,), ()]:
        with pytest.raises(ToytreeError):
            infer(tree, pd.Series(["A", "A"]), state_labels=labels)
    with pytest.raises(ToytreeError, match="absent"):
        infer(tree, pd.Series(["A", "A"]), state_labels=("B",))


def test_probability_metadata_and_conflicting_labels_rejected():
    """Reject incompatible probability inputs and state declarations."""
    tree = toytree.tree("(a,b);")
    tree.set_node_data(
        "X",
        {0: [0.1, 0.9]},
        metadata={"type": "probabilities", "state_labels": ["A", "B"]},
        inplace=True,
    )
    with pytest.raises(ToytreeError, match="not probabilities"):
        infer(tree)
    tree = tree.set_node_data(
        "X", {0: "A", 1: "B"}, metadata={"state_labels": ["A", "B"]}
    )
    with pytest.raises(ToytreeError, match="conflict"):
        infer(tree, state_labels=["A", "C"])


def test_branch_lengths_unused_and_package_api_matches():
    """Apply the rule without interpreting branch lengths as model parameters."""
    tree = toytree.tree("((a:0,b:0):0,c:0);").set_node_data("X", {0: "", 1: "", 2: "B"})
    expected = infer(tree)["data"]
    for node in tree:
        node._dist = float("nan")
    result = toytree.pcm.infer_ancestral_states_discrete_conjunctive(tree, "X")
    pd.testing.assert_frame_equal(result["data"], expected)


@pytest.mark.parametrize("marker", ["undetermined", "", "A"])
def test_unlabeled_state_is_output_only(marker):
    """Fill every unassigned output and record the marker without altering inputs."""
    tree = toytree.tree("(((a,b),c),d);")
    tree = tree.set_node_data("X", {0: "A", 1: "B", 2: "A"})
    before = infer(tree)["data"]["X_anc"].tolist()
    result = infer(tree, unlabeled_state=marker, inplace=True)
    assert result["data"]["X_anc"].tolist() == [
        marker if value is None else value for value in before
    ]
    meta = tree.feature_metadata["X_anc"]
    assert meta["state_labels"] == (("A", "B") if marker == "A" else ("A", "B", marker))
    assert meta["notes"]["unlabeled_state"] == marker
    assert infer(tree)["data"]["X_anc"].tolist() == before
    restored = toytree.tree(tree.write(features=["X", "X_anc"], include_metadata=True))
    assert restored.feature_metadata["X_anc"] == meta
    assert [node.X_anc for node in restored] == result["data"]["X_anc"].tolist()


def test_integer_unlabeled_state_and_invalid_replacements():
    """Retain integer markers and reject representation mismatches atomically."""
    tree = toytree.tree("((a,b),c);").set_node_data("X", {0: 1, 1: 0})
    result = infer(tree, unlabeled_state=-1)
    assert result["data"]["X_anc"].tolist() == [1, 0, -1, -1, -1]
    assert result["data"].attrs["feature_metadata"]["X_anc"]["state_labels"] == (
        0,
        1,
        -1,
    )
    for marker in ["unknown", True, -1.0, float("nan"), [1]]:
        with pytest.raises(ToytreeError):
            infer(tree, unlabeled_state=marker, inplace=True)
    assert "X_anc" not in tree.features
