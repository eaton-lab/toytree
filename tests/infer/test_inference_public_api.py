"""Keep experimental implementations outside the documented public interface."""

import json
from pathlib import Path

import pytest

import toytree


def test_supported_exports_match_release_inventory():
    """Every supported name resolves and unfinished modules stay unexported."""
    path = (
        Path(__file__).resolve().parents[2]
        / "validation/inference_release/public_api.json"
    )
    inventory = json.loads(path.read_text())
    expected = set(sum(inventory.values(), []))
    assert set(toytree.infer.__all__) == expected
    assert all(callable(getattr(toytree.infer, name)) for name in expected)
    for name in (
        "maximum_likelihood",
        "alien_tree",
        "maxcut",
        "supertrees",
        "dlc_reconcile",
    ):
        assert name not in expected


@pytest.mark.parametrize(
    "name",
    [
        "consistency_and_retention_indices",
        "neighbor_joining_tree",
        "bionj_tree",
        "upgma_tree",
        "infer_sequence_tree",
        "infer_sequence_tree_ml",
        "bootstrap_sequence_tree",
        "bootstrap_sequence_tree_ml",
    ],
)
def test_removed_inference_names_have_no_aliases(name):
    """The approved API rename does not retain deprecated entry points."""
    assert name not in toytree.infer.__all__
    assert not hasattr(toytree.infer, name)
