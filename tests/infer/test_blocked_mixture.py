"""Bounded category-state blocks preserve likelihood and derivative semantics."""

import numpy as np
import pytest


@pytest.mark.parametrize("shape", ["balanced", "ladder", "star", "unary", "single"])
@pytest.mark.parametrize("block_width", [1, 7, 1000])
@pytest.mark.parametrize("invariant", [False, True])
def test_blocked_category_scores(shape, block_width, invariant):
    """Block boundaries, mixtures, root stems, and changed models stay independent."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from validation.fast_search.blocked_mixture.kernel import Blocks

    trees = {
        "star": "(a:.1,b:.2,c:.3,d:.4);",
        "unary": "(((a:0):.1,b:.2):.1,c:.3);",
        "single": "a;",
    }
    tree = (
        toytree.tree(trees[shape])
        if shape in trees
        else (toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree)(
            12, treeheight=0.4
        )
    )
    tree.treenode._dist = 3
    rng = np.random.default_rng(38)
    data = rng.choice(list("ACGTRYSWKMBDHVN?-"), (tree.ntips, 41))
    data[:, -1] = "N"
    alignment = toytree.Alignment(data, names=tree.get_tip_labels())
    mixture = (
        toytree.infer.SiteRateMixture([0, 0.5, 2], [0.2, 0.3, 0.5])
        if invariant
        else toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    )
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(
                _SequencePruning(tree, alignment, model, "likelihood", mixture)
            )
    context = contexts[1]
    k, n = len(mixture.rates), tree.nnodes
    bytes_per_site = 8 * (k * (9 * n + 2) + 4 * n + 4 * context._workspace.degree + 4)
    blocks = Blocks(context, k, budget=bytes_per_site * block_width)
    expected_width = min(block_width, len(context.counts))
    assert blocks.size == expected_width
    lengths = np.array([node.dist for node in tree], dtype=float)
    for kappa in (3, 7):
        changed = toytree.infer.NucleotideModel(
            "HKY85", kappa=kappa, base_frequencies=[0.1, 0.2, 0.3, 0.4]
        )
        coords = ModelCoordinates(
            changed, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
        )
        derivatives = coords.derivatives(coords.starts)
        rate_derivatives = np.arange(k) * 0.01
        for item in contexts:
            item.model = changed
        expected = contexts[0].evaluate(lengths, True, derivatives, rate_derivatives)
        actual = blocks.evaluate(context, lengths, derivatives, rate_derivatives)
        for a, b in zip(actual, expected):
            np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)
        np.testing.assert_allclose(
            context.model_scores, contexts[0].model_scores, atol=1e-8, rtol=1e-10
        )
        np.testing.assert_allclose(
            context.alpha_score, contexts[0].alpha_score, atol=1e-8, rtol=1e-10
        )
    np.testing.assert_array_equal(alignment.to_numpy(), data.astype("S1"))
    np.testing.assert_array_equal(lengths, [node.dist for node in tree])
