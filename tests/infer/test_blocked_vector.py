"""Bounded category-state blocks preserve likelihood and derivative semantics."""

import numpy as np
import pytest


@pytest.mark.parametrize("implementation", ["prototype", "production"])
@pytest.mark.parametrize("shape", ["balanced", "ladder", "star", "unary", "single"])
@pytest.mark.parametrize("block_width", [1, 7, 1000])
@pytest.mark.parametrize("invariant", [False, True])
def test_vector_blocked_category_scores(shape, block_width, invariant, implementation):
    """Block boundaries, mixtures, root stems, and changed models stay independent."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    if implementation == "production":
        from toytree.infer.src.likelihood._sequence_mixture_workspace import (
            MixtureWorkspace as Blocks,
        )
    else:
        from validation.fast_search.blocked_vector.kernel import Blocks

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
    assert (
        sum(
            getattr(blocks, name).nbytes
            for name in (
                "partial",
                "contribution",
                "logs",
                "outside",
                "prefix",
                "suffix",
            )
        )
        <= bytes_per_site * block_width
    )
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
        assert context.evaluations == contexts[0].evaluations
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


@pytest.mark.parametrize("implementation", ["prototype", "production"])
@pytest.mark.parametrize(
    "failure", ["none", "invalid_sites", "transitions", "derivatives"]
)
def test_vector_blocks_preserve_logical_evaluation_counts(failure, implementation):
    """Block size does not consume additional full-alignment budget units."""
    pytest.importorskip("numba")
    from unittest.mock import patch
    import toytree
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates

    if implementation == "production":
        from toytree.infer.src.likelihood._sequence_mixture_workspace import (
            MixtureWorkspace as Blocks,
        )
    else:
        from validation.fast_search.blocked_vector.kernel import Blocks

    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    alignment = toytree.Alignment({"a": "ACGTACGT", "b": "CGTACGTA", "c": "TACGTACG"})
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    with search_configuration(SearchConfig(pruning_backend="numba")):
        contexts = [
            _SequencePruning(tree, alignment, model, "likelihood", mixture)
            for _ in range(2)
        ]
    lengths = np.array([n.dist for n in tree])
    if failure == "invalid_sites":
        lengths[:] = 0
    coordinates = ModelCoordinates(model, ("kappa",), (0.001, 1000), 1e-6)
    derivatives = coordinates.derivatives(coordinates.starts)
    results = []
    for index, context in enumerate(contexts):
        k, n = len(mixture.rates), tree.nnodes
        budget = 8 * (k * (9 * n + 2) + 4 * n + 4 * context._workspace.degree + 4)
        blocks = Blocks(context, k, budget=budget)
        method = (
            "_transitions" if failure == "transitions" else "_transition_derivatives"
        )
        original = getattr(context, method)
        calls = [0]

        def injected(*args):
            calls[0] += 1
            if calls[0] == 2:
                raise RuntimeError("injected diagnostic failure")
            return original(*args)

        with (
            patch.object(
                context,
                method,
                injected if failure in ("transitions", "derivatives") else original,
            ),
            patch(
                "toytree.infer.src.likelihood._sequence_mixture_workspace.can_allocate",
                return_value=False,
            ),
        ):
            if failure in ("transitions", "derivatives"):
                with pytest.raises(RuntimeError, match="injected diagnostic failure"):
                    (
                        context.evaluate(lengths, True, derivatives)
                        if index == 0
                        else blocks.evaluate(context, lengths, derivatives, None)
                    )
            else:
                results.append(
                    context.evaluate(lengths, True, derivatives)
                    if index == 0
                    else blocks.evaluate(context, lengths, derivatives, None)
                )
    assert contexts[0].evaluations == contexts[1].evaluations
    if results:
        for old, new in zip(*results):
            if old is None:
                assert new is None
            else:
                np.testing.assert_allclose(new, old, atol=1e-8, rtol=1e-10)


def test_production_mixture_budget_falls_back_without_oversized_buffers(monkeypatch):
    """The ordinary evaluator remains available when one block cannot fit."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood import _sequence_mixture_workspace as workspace
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )

    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    model = toytree.infer.NucleotideModel("JC69")
    rates = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    data = toytree.Alignment({"a": "ACGTRN", "b": "CGTANN", "c": "TACGRN"})
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(_SequencePruning(tree, data, model, "likelihood", rates))
    monkeypatch.setattr(workspace, "_BUFFER_BUDGET", 1)
    lengths = np.array([n.dist for n in tree])
    old, new = [c.evaluate(lengths, gradient=True) for c in contexts]
    for a, b in zip(old, new):
        np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)
    assert contexts[0].evaluations == contexts[1].evaluations
    assert not hasattr(contexts[1], "_mixture_workspace")
    with pytest.raises(ValueError, match="cannot hold one pattern"):
        workspace.MixtureWorkspace(contexts[1], len(rates.rates), budget=1)
