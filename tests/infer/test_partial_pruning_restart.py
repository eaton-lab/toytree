"""A scaled restart preserves completed descendants and independent scores."""

import numpy as np
import pytest


def test_restart_preserves_completed_subtree():
    """The second internal node is fragile; the first must not be recomputed."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_pruning_numba import _forward_scaled, forward

    partials = np.full((7, 2, 4), np.nan)
    partials[:4] = [[[1, 0, 0, 0], [1, 1, 1, 1]]] * 4
    transitions = np.full((6, 4, 4), 0.25)
    # Individual transitions are safe, but the second clade's product is tiny.
    transitions[2:4, 0, 0] = 1e-40
    transitions[2:4, 0, 1:] = (1 - 1e-40) / 3
    offsets = np.array([0, 0, 0, 0, 0, 2, 4, 6])
    children = np.array([0, 1, 2, 3, 4, 5])
    pi, unknown = np.full(4, 0.25), np.array([False, True])
    expected = partials.copy()
    old = _forward_scaled(
        expected,
        np.zeros((7, 2)),
        np.empty_like(partials),
        transitions,
        offsets,
        children,
        4,
        pi,
        unknown,
        True,
    )
    for save in (False, True):
        actual, logs = partials.copy(), np.zeros((7, 2))
        contributions = np.empty_like(actual) if save else np.empty((0, 0, 0))
        new = forward(
            actual,
            logs,
            contributions,
            transitions,
            offsets,
            children,
            4,
            pi,
            unknown,
            save,
        )
        np.testing.assert_allclose(new[1], old[1], rtol=0, atol=1e-14)
        np.testing.assert_array_equal(actual[:4], partials[:4])
        # The earlier clade retains its valid adaptive representation.
        np.testing.assert_array_equal(actual[4, 0], np.full(4, 0.0625))
        np.testing.assert_array_equal(logs[4], [0, 0])
        assert expected[4, 0].max() == 1
        assert new[1][1] == 0


@pytest.mark.parametrize("shape", ["balanced", "ladder", "star"])
@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
def test_restart_scores_and_gradients_after_model_changes(shape, mixture):
    """Mixed scaling representations support reverse pruning and changed models."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    if shape == "star":
        tree = toytree.tree("(" + ",".join(f"t{i}:0.1" for i in range(300)) + ");")
    else:
        make = toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree
        tree = make(300, treeheight=2)
    rng = np.random.default_rng(812)
    alignment = toytree.Alignment(
        rng.choice(list("ACGTRYN-"), (300, 24)),
        names=tree.get_tip_labels(),
    )
    rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.5)
        if mixture == "gamma"
        else toytree.infer.SiteRateMixture([0, 2], [0.2, 0.8])
        if mixture == "invariant"
        else None
    )
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(
                _SequencePruning(
                    tree,
                    alignment,
                    toytree.infer.NucleotideModel("HKY85", base_frequencies=[0.25] * 4),
                    "likelihood",
                    rates,
                )
            )
    lengths = np.array([node.dist for node in tree])
    for kappa in (2, 9):
        model = toytree.infer.NucleotideModel(
            "HKY85",
            kappa=kappa,
            base_frequencies=[0.1, 0.2, 0.3, 0.4],
        )
        coordinates = ModelCoordinates(
            model,
            ("kappa", "base_frequencies"),
            (0.001, 1000),
            1e-6,
        )
        results = []
        for context in contexts:
            context.model = model
            results.append(
                context.evaluate(
                    lengths,
                    gradient=True,
                    model_derivatives=coordinates.derivatives(coordinates.starts),
                )
            )
        for expected, actual in zip(*results):
            np.testing.assert_allclose(actual, expected, atol=1e-8, rtol=1e-10)
        np.testing.assert_allclose(
            contexts[1].model_scores,
            contexts[0].model_scores,
            atol=1e-8,
            rtol=1e-10,
        )
