"""Differential scores and derivatives for the four-state reduction optimization."""

from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood import sequence_tree as module


@pytest.fixture(autouse=True)
def numpy_arithmetic_contract(monkeypatch):
    """Preserve historical exact NumPy arithmetic and work-count contracts.

    Cross-backend numerical and workspace checks live in test_pruning_workspace.
    """
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numpy")


@pytest.mark.parametrize("n", [4, 12])
@pytest.mark.parametrize("gamma", [False, True])
def test_reference_scores_and_gradients(n, gamma):
    """Retain exact likelihoods and gradients with missing and partial states."""
    namespace = vars(module).copy()
    path = (
        Path(__file__).resolve().parents[2]
        / "validation/inference_release/pruning_reference.py"
    )
    exec(compile(path.read_text(), str(path), "exec"), namespace)

    class Reference(module._SequencePruning):
        _evaluate_category = namespace["_evaluate_category"]

    tree = toytree.rtree.imbtree(n, treeheight=0.3).unroot()
    data = tree.pcm.simulate_sequence_alignment(250, seed=517, return_type="alignment")
    array = data.to_numpy()
    array[0, :4] = ["R", "N", "?", "Y"]
    data = toytree.Alignment(array, names=data.names)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    contexts = [
        cls(tree, data, model, "likelihood", mixture)
        for cls in (Reference, module._SequencePruning)
    ]
    lengths = np.array([node.dist for node in tree])
    expected = contexts[0].evaluate(lengths, gradient=True)
    actual = contexts[1].evaluate(lengths, gradient=True)
    for a, b in zip(actual, expected):
        np.testing.assert_array_equal(a, b)


def test_four_state_reduction_arithmetic():
    """Keep signed, zero and extreme four-state sums identical to NumPy."""
    rng = np.random.default_rng(175)
    values = rng.normal(size=(1000, 4)) * np.exp(rng.uniform(-500, 500, size=(1000, 4)))
    values[0] = 0
    np.testing.assert_array_equal(module._sum_states(values), values.sum(axis=1))
