"""Hand-calculated diversification references and tree-ensemble contracts."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError


@pytest.mark.parametrize(
    "newick,expected",
    [
        ("((a:1,b:1):1,c:2);", [1.5, 1.5, 2]),
        ("((a:1,b:2,c:3):6,d:4);", [3, 4, 5, 4]),
        ("(((a:1,b:1):2,c:3):4,d:5);", [3, 3, 5, 5]),
        ("(a:0,b:0);", [0, 0]),
    ],
)
def test_equal_splits_pendant_and_branching_weights(newick, expected):
    """Every branch is shared at each downstream branching event, once per tip."""
    tree = toytree.tree(newick)
    tree.treenode._dist = 100  # Root stem is excluded.
    actual = toytree.pcm.get_equal_splits(tree)
    assert list(actual.index) == tree.get_tip_labels()
    assert len(actual) == tree.ntips
    np.testing.assert_allclose(actual, expected)
    with np.errstate(divide="ignore"):
        dr = 1 / np.asarray(expected, dtype=float)
    np.testing.assert_allclose(toytree.pcm.get_tip_level_diversification(tree), dr)


@pytest.mark.parametrize("njobs", [1, 2, 8])
def test_ensemble_order_percentiles_and_files(tmp_path, njobs):
    """Tree files and reordered tips give exactly the same corrected summaries."""
    a = toytree.tree("((a:1,b:1):1,c:2);")
    b = toytree.tree("(c:8,(b:4,a:4):4);")
    trees = toytree.mtree([a, b])
    expected = pd.DataFrame([[1.5, 6], [1.5, 6], [2, 8]], index=["a", "b", "c"])
    actual = toytree.pcm.get_equal_splits(trees, njobs=njobs)
    np.testing.assert_array_equal(actual["mean"], expected.mean(axis=1))
    np.testing.assert_array_equal(actual["std"], expected.std(axis=1))
    np.testing.assert_array_equal(
        actual[["2.5%", "97.5%"]].T, np.percentile(expected, [2.5, 97.5], axis=1)
    )
    path = tmp_path / "trees.nwk"
    path.write_text(a.write() + "\n\n" + b.write() + "\n")
    pd.testing.assert_frame_equal(
        actual, toytree.pcm.get_equal_splits(str(path), njobs=njobs)
    )
    pd.testing.assert_frame_equal(
        actual, toytree.pcm.get_equal_splits(path, njobs=njobs)
    )


def test_single_tree_summary_and_invalid_identities(tmp_path):
    """One tree has no sample SD; aliases and mismatched taxon sets are errors."""
    from toytree.pcm.src._shared.utils import calculate_posterior
    from toytree.pcm.src.diversification.diversification import _get_equal_splits

    tree = toytree.tree("(a:1,b:2);")
    actual = calculate_posterior(_get_equal_splits, tree)
    np.testing.assert_array_equal(actual["mean"], [1, 2])
    assert actual["std"].isna().all()
    for trees in ([], [tree, toytree.tree("(a:1,c:2);")], [toytree.tree("(a:1,a:2);")]):
        with pytest.raises(ToytreeError):
            toytree.pcm.get_equal_splits(trees, njobs=2)
    with pytest.raises(ToytreeError):
        toytree.pcm.get_equal_splits(toytree.tree("(a:1,a:2);"))
    for jobs in (0, -1, True, 1.5):
        with pytest.raises(ToytreeError):
            calculate_posterior(_get_equal_splits, tree, njobs=jobs)
    empty = tmp_path / "empty.nwk"
    empty.write_text("")
    with pytest.raises(ToytreeError):
        toytree.pcm.get_equal_splits(str(empty))


def test_invalid_branch_lengths_and_red_internal_nodes():
    """RED includes the first internal node and rejects invalid branch lengths."""
    tree = toytree.tree("((a:1,b:1):1,c:2);")
    red = toytree.pcm.get_relative_evolutionary_divergence(tree)
    assert red == {0: 1, 1: 1, 2: 1, 3: 0.5, 4: 0}
    for invalid in (-1, float("nan"), float("inf")):
        tree[0]._dist = invalid
        for function in (
            toytree.pcm.get_equal_splits,
            toytree.pcm.get_relative_evolutionary_divergence,
        ):
            with pytest.raises(ToytreeError):
                function(tree)
