"""Offline validation of applying published ages to an existing topology."""

import warnings
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.otol.src import timetree
from toytree.utils import ToytreeError


@pytest.fixture
def dated_inputs(monkeypatch):
    """Retrieve a real-shaped age table through mocked TimeTree responses."""
    tree = toytree.tree("((A,B)X,C)R;").set_node_data(
        "ncbi_id",
        {0: 11, 1: 22, 2: 33, 3: 111},
    )
    tree[0].custom = {"preserved": [1, 2]}
    client = timetree._TimeTreeClient(cache=False)
    monkeypatch.setattr(
        client,
        "fetch_json_timetree_pairwise",
        lambda a, b, **kwargs: {"precomputed_age": 4 if {a, b} == {11, 22} else 10},
    )
    monkeypatch.setattr(timetree, "_DEFAULT_CLIENT", client)
    ages = toytree.otol.get_timetree_node_ages(tree, on_error="raise")
    return tree, ages


@pytest.mark.parametrize("inplace", [False, True])
def test_application_preserves_topology_metadata_and_provenance(
    dated_inputs, monkeypatch, inplace
):
    """Apply final ages without fetching, reindexing, or altering the table."""
    tree, ages = dated_inputs
    before = tree.copy()
    table_before = ages.copy(deep=True)
    attributes_before = deepcopy(ages.attrs)
    ages["age_raw"] = 999.0
    table_before["age_raw"] = 999.0
    tree.treenode._dist = 7
    nodes = list(tree)

    def no_network():
        raise AssertionError("application must not initialize a network client")

    monkeypatch.setattr(timetree, "_get_default_client", no_network)
    result = toytree.otol.apply_timetree_node_ages(tree, ages, inplace=inplace)
    assert (result is tree) == inplace
    assert [n.height for n in result] == [0, 0, 0, 4, 10]
    assert [n.dist for n in result] == [4, 4, 10, 6, 0]
    assert result[0].custom == before[0].custom
    assert [n.ncbi_id for n in result[:3]] == [11, 22, 33]
    assert result.get_tip_labels() == before.get_tip_labels()
    assert [(n.idx, n.up.idx) for n in result if not n.is_root()] == [
        (n.idx, n.up.idx) for n in before if not n.is_root()
    ]
    if inplace:
        assert all(a is b for a, b in zip(nodes, result))
    else:
        assert [n.height for n in tree] == [n.height for n in before]
        assert tree.treenode.dist == 7
        result[0].custom["preserved"].append(3)
        assert tree[0].custom == before[0].custom
    pd.testing.assert_frame_equal(ages, table_before)
    assert ages.attrs == attributes_before


def test_shuffled_rows_and_imputed_values_are_accepted(dated_inputs):
    """Use final values by index, not row order or original retrieval status."""
    tree, ages = dated_inputs
    ages = ages.iloc[::-1].copy()
    ages["status"] = "unresolved"
    ages["age_set_method"] = "imputed_edge_count"
    result = toytree.otol.apply_timetree_node_ages(tree, ages)
    assert result[3].height == 4
    assert result[4].height == 10


@pytest.mark.parametrize(
    "value", [None, pd.NA, np.nan, np.inf, -np.inf, -1, True, np.bool_(False), "4", 4j]
)
def test_invalid_ages_fail_without_mutation(dated_inputs, value):
    """Reject invalid values even if the caller requested in-place changes."""
    tree, ages = dated_inputs
    ages["age"] = ages["age"].astype(object)
    ages.at[3, "age"] = value
    before = tree.copy()
    saved = ages.copy(deep=True)
    with pytest.raises(ToytreeError, match="nodes.*3"):
        toytree.otol.apply_timetree_node_ages(tree, ages, inplace=True)
    assert [n.height for n in tree] == [n.height for n in before]
    assert [n.dist for n in tree] == [n.dist for n in before]
    pd.testing.assert_frame_equal(ages, saved)


@pytest.mark.parametrize(
    "index", [[3, 3], ["3", "4"], [3.0, 4.0], [True, 4], [2, 4], [3, 5]]
)
def test_invalid_indices_are_rejected(dated_inputs, index):
    """Indices must uniquely identify exactly this tree's internal nodes."""
    tree, ages = dated_inputs
    ages.index = index
    with pytest.raises(ToytreeError, match="indices"):
        toytree.otol.apply_timetree_node_ages(tree, ages)


def test_missing_root_and_duplicate_age_columns_are_rejected(dated_inputs):
    """Reject incomplete coverage and ambiguous columns."""
    tree, ages = dated_inputs
    with pytest.raises(ToytreeError, match="missing.*4"):
        toytree.otol.apply_timetree_node_ages(tree, ages.drop(index=4))
    duplicated = pd.concat([ages[["age"]], ages[["age"]]], axis=1)
    with pytest.raises(ToytreeError, match="exactly one"):
        toytree.otol.apply_timetree_node_ages(tree, duplicated)


@pytest.mark.parametrize(
    "values, message", [([11, 10], "edges.*4, 3"), ([0, 0], "Root node 4")]
)
def test_invalid_chronology_is_atomic(dated_inputs, values, message):
    """Reject inversions and zero root age without partial updates."""
    tree, ages = dated_inputs
    ages["age"] = values
    original = [n.dist for n in tree]
    with pytest.raises(ToytreeError, match=message):
        toytree.otol.apply_timetree_node_ages(tree, ages, inplace=True)
    assert [n.dist for n in tree] == original


def test_equal_parent_child_ages_are_not_perturbed(dated_inputs):
    """A genuine zero-length branch is retained without a numerical floor."""
    tree, ages = dated_inputs
    ages["age"] = [10, 10]
    result = toytree.otol.apply_timetree_node_ages(tree, ages)
    assert result[3].dist == 0


@pytest.mark.parametrize(
    "newick, values", [("(A,B,C);", [10]), ("(((A,B)X)Y,C)R;", [4, 6, 10])]
)
def test_polytomies_and_unary_nodes_are_preserved(newick, values):
    """Do not reject root multifurcations or collapse supplied unary dates."""
    tree = toytree.tree(newick)
    ages = pd.DataFrame({"age": values}, index=range(tree.ntips, tree.nnodes))
    timetree._stamp_timetree_table(tree, ages)
    result = toytree.otol.apply_timetree_node_ages(tree, ages)
    assert [len(n.children) for n in result] == [len(n.children) for n in tree]
    assert [n.height for n in result[: result.ntips]] == [0] * tree.ntips
    assert [n.height for n in result[result.ntips :]] == values


@pytest.mark.parametrize("change", ["topology", "order", "name", "identifier"])
def test_stale_table_is_rejected(dated_inputs, change):
    """Detect topology, index-order, and tip-identity changes."""
    tree, ages = dated_inputs
    if change in ("topology", "order"):
        newick = "(A,(B,C)X)R;" if change == "topology" else "(C,(B,A)X)R;"
        tree = toytree.tree(newick).set_node_data(
            "ncbi_id", {"A": 11, "B": 22, "C": 33}
        )
    elif change == "name":
        tree[0].name = "other"
    else:
        tree[0].ncbi_id = 999
    with pytest.raises(ToytreeError, match="does not match"):
        toytree.otol.apply_timetree_node_ages(tree, ages)


def test_matching_copy_with_changed_lengths_is_accepted(dated_inputs):
    """Original placeholder lengths are irrelevant to table correspondence."""
    tree, ages = dated_inputs
    copy = tree.copy()
    for node in copy:
        node._dist *= 7
    copy._update()
    result = toytree.otol.apply_timetree_node_ages(copy, ages)
    assert result.treenode.height == 10


@pytest.mark.parametrize(
    "metadata",
    [
        None,
        {},
        {"version": 2},
        {"version": 1, "age_units": "years", "tree_signature": "x"},
    ],
)
def test_malformed_provenance_is_not_treated_as_absent(dated_inputs, metadata):
    """Do not silently bypass malformed or unsupported identity metadata."""
    tree, ages = dated_inputs
    ages.attrs["toytree_timetree"] = metadata
    with pytest.raises(ToytreeError, match="metadata"):
        toytree.otol.apply_timetree_node_ages(tree, ages)


def test_legacy_table_warns_and_warning_as_error_is_atomic(dated_inputs):
    """Allow old/CSV tables explicitly, without claiming identity verification."""
    tree, ages = dated_inputs
    ages.attrs.clear()
    before = [n.dist for n in tree]
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        with pytest.raises(UserWarning, match="cannot be verified"):
            toytree.otol.apply_timetree_node_ages(tree, ages, inplace=True)
    assert [n.dist for n in tree] == before
    with pytest.warns(UserWarning, match="cannot be verified"):
        result = toytree.otol.apply_timetree_node_ages(tree, ages)
    assert result.treenode.height == 10


def test_bad_input_types_are_rejected(dated_inputs):
    """Require an actual tree, DataFrame, and Boolean mutation choice."""
    tree, ages = dated_inputs
    for bad_tree in [None, "(A,B);", toytree.ToyTree(toytree.Node(name="A"))]:
        with pytest.raises(ToytreeError, match="at least two"):
            toytree.otol.apply_timetree_node_ages(bad_tree, ages)
    with pytest.raises(ToytreeError, match="DataFrame"):
        toytree.otol.apply_timetree_node_ages(tree, ages["age"])
    with pytest.raises(ToytreeError, match="inplace"):
        toytree.otol.apply_timetree_node_ages(tree, ages, inplace=1)


def test_retrieval_records_signature_and_units(dated_inputs):
    """The public retrieval path supplies JSON-serializable identity metadata."""
    tree, ages = dated_inputs
    assert ages.attrs["toytree_timetree"] == {
        "version": 1,
        "tree_signature": timetree._timetree_tree_signature(tree),
        "age_units": "Ma",
    }
