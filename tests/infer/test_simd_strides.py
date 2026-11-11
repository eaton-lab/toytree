"""Vector loads require contiguous states, not contiguous node/pattern axes."""

import numpy as np
import pytest


@pytest.mark.parametrize("implementation", ["prototype", "production", "ordinary"])
@pytest.mark.parametrize(
    "layout", ["padded_sites", "strided_states", "reversed_states", "fortran"]
)
@pytest.mark.parametrize("gamma", [False, True])
def test_vector_pruning_strides_and_scalar_fallback(layout, gamma, implementation):
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates

    if implementation == "production":
        from toytree.infer.src.likelihood._sequence_pruning_block_numba import forward
    elif implementation == "ordinary":
        from toytree.infer.src.likelihood._sequence_pruning_simd_numba import forward
    else:
        from validation.fast_search.simd_scaled.kernel import forward

    tree = toytree.rtree.baltree(12, treeheight=0.3)
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    data = toytree.Alignment(
        np.random.default_rng(321).choice(list("ACGTRN-"), (12, 31)),
        names=tree.get_tip_labels(),
    )
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(_SequencePruning(tree, data, model, "likelihood", mixture))
    context = contexts[1]
    n, m, _ = context._partials.shape
    if layout == "padded_sites":
        storage = np.empty((n, m + 3, 4))[:, :m]
    elif layout == "strided_states":
        storage = np.empty((n, m, 8))[:, :, ::2]
    elif layout == "reversed_states":
        storage = np.empty((n, m, 4))[:, :, ::-1]
    else:
        storage = np.empty((n, m, 4), order="F")
    storage[: context.ntips] = context._partials[: context.ntips]
    context._partials = storage
    context._workspace.forward = forward
    coordinates = ModelCoordinates(
        model, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
    )
    options = dict(
        gradient=True, model_derivatives=coordinates.derivatives(coordinates.starts)
    )
    lengths = np.array([node.dist for node in tree])
    expected, actual = [c.evaluate(lengths, **options) for c in contexts]
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)
    np.testing.assert_allclose(
        context.model_scores, contexts[0].model_scores, atol=1e-8, rtol=1e-10
    )
