"""Singleton indexing preserves grouped-edge allocations and fitted results."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood import sequence_tree
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration


def test_mapping_handles_order_empty_and_shared_splits():
    """Only genuinely one-to-one split mappings use the indexed path."""
    np.testing.assert_array_equal(
        sequence_tree._single_edge_indices([(2, [3]), (1, [0])]), [3, 0]
    )
    assert sequence_tree._single_edge_indices([(1, [0, 1]), (2, [3])]) is None
    assert sequence_tree._single_edge_indices([]).dtype == np.dtype(np.intp)


@pytest.mark.parametrize(
    "newick",
    [
        "((a:.1,b:.2):.1,c:.1,d:.2);",
        "((a:.1,b:.2):.1,(c:.1,d:.2):.2);",
        "(((a:.1,b:.2):.1):.05,c:.1,d:.2);",
    ],
)
@pytest.mark.parametrize("backend", ["numpy", "numba"])
def test_complete_fit_matches_original_mapping(newick, backend, monkeypatch):
    """Exact differential fits cover free stems, binary roots and unary chains."""
    if backend == "numba":
        pytest.importorskip("numba")
    tree = toytree.tree(newick)
    tree.treenode._dist = 0.7
    before = tree.write()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    data = tree.pcm.simulate_sequence_alignment(500, model=model, seed=4)
    kwargs = dict(model=model, fit_parameters=("kappa",), full=True)
    with search_configuration(SearchConfig(pruning_backend=backend)):
        actual = toytree.infer.fit_sequence_tree(tree, data, **kwargs)
        monkeypatch.setattr(sequence_tree, "_single_edge_indices", lambda groups: None)
        expected = toytree.infer.fit_sequence_tree(tree, data, **kwargs)
    assert actual["tree"].write() == expected["tree"].write()
    assert actual["log_likelihood"] == expected["log_likelihood"]
    np.testing.assert_equal(
        actual["solver"]["verification"], expected["solver"]["verification"]
    )
    assert actual["tree"].treenode.dist == 0.7
    assert tree.write() == before
