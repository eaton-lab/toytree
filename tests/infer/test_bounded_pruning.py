"""Per-pattern scaling prototype retains independently checked likelihoods."""

import numpy as np
import pytest


@pytest.mark.parametrize(
    "kernel_name",
    [
        "bounded_pruning",
        "specialized_pruning",
        "vector_pruning",
        "soa_pruning",
        "bounded_reverse",
        "adaptive_reverse",
        "production_reverse",
        "persistent_soa",
        "simd_pruning",
        "simd_reverse",
        "simd_scaled",
    ],
)
@pytest.mark.parametrize("shape", ["balanced", "ladder", "star"])
@pytest.mark.parametrize("scale", [0.001, 1.0, 100.0])
def test_bounded_pruning_reverse_compatibility(shape, scale, kernel_name):
    """Scaled and unscaled patterns coexist without changing branch scores."""
    pytest.importorskip("numba")
    from importlib import import_module

    import toytree
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    direction = "reverse" if kernel_name.endswith("reverse") else "forward"
    module_name = (
        "toytree.infer.src.likelihood._sequence_pruning_bounded_numba"
        if kernel_name == "production_reverse"
        else f"validation.fast_search.{kernel_name}.kernel"
    )
    candidate = getattr(import_module(module_name), direction)

    tree = (
        toytree.tree("(" + ",".join(f"t{i}:.1" for i in range(300)) + ");")
        if shape == "star"
        else (toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree)(
            300, treeheight=2
        )
    )
    rng = np.random.default_rng(917)
    chars = rng.choice(list("ACGTRYN-"), (300, 31))
    chars[:, :2] = "A"
    chars[:, -1] = "N"
    alignment = toytree.Alignment(chars, names=tree.get_tip_labels())
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=4, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(_SequencePruning(tree, alignment, model, "likelihood"))
    if kernel_name == "persistent_soa":
        storage = np.empty((contexts[1]._partials.shape[0], 4, contexts[1]._partials.shape[1]))
        storage[:contexts[1].ntips] = contexts[1]._partials[:contexts[1].ntips].transpose(0, 2, 1)
        contexts[1]._partials = storage.transpose(0, 2, 1)
    setattr(contexts[1]._workspace, direction, candidate)
    lengths = np.array([node.dist for node in tree]) * scale
    expected, actual = [c.evaluate(lengths, gradient=True) for c in contexts]
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)


@pytest.mark.parametrize(
    "kernel_name",
    [
        "bounded_pruning",
        "specialized_pruning",
        "vector_pruning",
        "soa_pruning",
        "bounded_reverse",
        "adaptive_reverse",
        "production_reverse",
        "persistent_soa",
        "simd_pruning",
        "simd_reverse",
        "simd_scaled",
    ],
)
@pytest.mark.parametrize("mixture_kind", ["constant", "gamma", "invariant"])
@pytest.mark.parametrize("edge_case", ["positive", "zero", "tiny", "skewed"])
def test_bounded_pruning_boundaries_and_model_gradients(
    mixture_kind, edge_case, kernel_name
):
    """Exercise eligible mixtures and fallback with independent model scores."""
    pytest.importorskip("numba")
    from importlib import import_module

    import toytree
    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    direction = "reverse" if kernel_name.endswith("reverse") else "forward"
    module_name = (
        "toytree.infer.src.likelihood._sequence_pruning_bounded_numba"
        if kernel_name == "production_reverse"
        else f"validation.fast_search.{kernel_name}.kernel"
    )
    candidate = getattr(import_module(module_name), direction)

    tree = toytree.rtree.baltree(12, treeheight=0.5)
    rng = np.random.default_rng(119)
    chars = rng.choice(list("ACGTRYSWKMBDHVN-.?"), (12, 47))
    chars[:, -1] = "N"
    alignment = toytree.Alignment(chars, names=tree.get_tip_labels())
    pi = [1e-17, 0.2, 0.3, 0.5] if edge_case == "skewed" else [0.1, 0.2, 0.3, 0.4]
    model = toytree.infer.NucleotideModel("HKY85", kappa=3, base_frequencies=pi)
    mixture = None
    if mixture_kind == "gamma":
        mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.5)
    elif mixture_kind == "invariant":
        mixture = toytree.infer.SiteRateMixture([0, 1], [0.2, 0.8])
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(
                _SequencePruning(tree, alignment, model, "likelihood", mixture)
            )
    if kernel_name == "persistent_soa":
        storage = np.empty((contexts[1]._partials.shape[0], 4, contexts[1]._partials.shape[1]))
        storage[:contexts[1].ntips] = contexts[1]._partials[:contexts[1].ntips].transpose(0, 2, 1)
        contexts[1]._partials = storage.transpose(0, 2, 1)
    setattr(contexts[1]._workspace, direction, candidate)
    lengths = np.array([node.dist for node in tree])
    if edge_case in ("zero", "tiny"):
        lengths[0] = 0.0 if edge_case == "zero" else 1e-80
    coordinates = ModelCoordinates(model, ("kappa",), (0.001, 1000), 1e-6)
    options = dict(
        gradient=True, model_derivatives=coordinates.derivatives(coordinates.starts)
    )
    expected, actual = [context.evaluate(lengths, **options) for context in contexts]
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)
    np.testing.assert_allclose(
        contexts[1].model_scores, contexts[0].model_scores, atol=1e-8, rtol=1e-10
    )
