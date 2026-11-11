"""BLAS sensitivity reductions match independently normalized NumPy pruning."""

import numpy as np
import pytest


@pytest.mark.parametrize("shape", ["balanced", "ladder", "star"])
@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
def test_blas_reverse_scores_after_model_changes(shape, mixture):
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


def test_subnormal_denominator_retains_reference_path():
    """A finite score must survive an overflowing intermediate reciprocal."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_pruning_blas_numba import reverse
    from toytree.infer.src.likelihood._sequence_pruning_numba import reverse as original

    partials = np.ones((2, 1, 4))
    partials[0] = 1e-310
    contributions = partials.copy()
    transitions = np.eye(4)[None]
    derivatives = 0.1 * transitions
    offsets = np.array([0, 0, 1])
    children = np.array([0])
    args = (
        partials,
        contributions,
        transitions,
        derivatives,
        offsets,
        children,
        np.full(4, 0.25),
        np.ones(1),
        np.zeros(1, dtype=bool),
    )

    def run(function):
        return function(
            *args, np.empty_like(partials), np.empty((1, 1, 4)), np.empty((1, 4)), False
        )

    expected, actual = run(original), run(reverse)
    assert np.isfinite(actual[0]).all()
    np.testing.assert_array_equal(actual[0], expected[0])
    np.testing.assert_array_equal(actual[1], expected[1])
