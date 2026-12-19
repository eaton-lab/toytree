"""Independent fixed-edge caches preserve positive-state likelihood probes."""

import numpy as np
import pytest


@pytest.mark.parametrize("implementation", ["prototype", "production"])
@pytest.mark.parametrize("shape", ["binary", "ladder", "unary", "star", "single"])
@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
def test_prepared_fixed_edge_cache(shape, mixture, implementation):
    """Retain scaled factors, edge probes, stems, and owned category arrays."""
    pytest.importorskip("numba")
    import toytree

    if implementation == "production":
        from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
    else:
        from validation.fast_search.positive_mixture_probe.cache import (
            PreparedEdgeLikelihood as FixedEdgeLikelihood,
        )
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from validation.inference_cleanup.import_snapshot import load_snapshot
    ReferenceCache = load_snapshot('validation.fast_search.compiled_edge_cache.reference').FixedEdgeLikelihood

    examples = {
        "binary": "((a:.1,b:.2):.2,c:.1,d:.3);",
        "unary": "(((a:.1):.2,b:.1):.1,c:.3);",
        "star": "(a:.1,b:.2,c:.3,d:.1);",
        "single": "a;",
    }
    tree = (
        toytree.tree(examples[shape])
        if shape != "ladder"
        else toytree.rtree.imbtree(40, treeheight=2)
    )
    tree.treenode._dist = 3.0
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mixture == "gamma"
        else toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
        if mixture == "invariant"
        else None
    )
    rng = np.random.default_rng(77)
    data = rng.choice(list("ACGTRYSN?-"), (tree.ntips, 31))
    data[:, -1] = "N"
    alignment = toytree.Alignment(data, names=tree.get_tip_labels())
    with search_configuration(SearchConfig(pruning_backend="numba")):
        context = _SequencePruning(tree, alignment, model, "likelihood", rates)
    lengths = np.array([n.dist for n in tree], dtype=float)
    groups = [(i, [i]) for i in range(tree.nnodes - 1)]
    original = ReferenceCache(context, lengths, groups)
    candidate = FixedEdgeLikelihood(context, lengths, groups)
    for old, new in zip(original.categories, candidate.categories):
        for child in old:
            for a, b in zip(old[child], new[child]):
                np.testing.assert_allclose(a, b, atol=1e-12, rtol=1e-12)
    for index in range(len(groups)):
        for value in (0.0, lengths[index], 10.0):
            before = context.evaluations
            old = original.objective(index, value)
            old_evaluations = context.evaluations - before
            before = context.evaluations
            new = candidate.objective(index, value)
            assert context.evaluations - before == old_evaluations
            np.testing.assert_allclose(new, old, atol=1e-10, rtol=1e-12)
    np.testing.assert_array_equal(lengths, [n.dist for n in tree])
    np.testing.assert_array_equal(alignment.to_numpy(), data.astype("S1"))


@pytest.mark.parametrize("implementation", ["prototype", "production"])
def test_prepared_probe_retains_log_space_underflow_fallback(implementation):
    """A suppressed category can be the only one permitting the observations."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood._sequence_edge_numba import objective as reference

    if implementation == "production":
        from toytree.infer.src.likelihood._sequence_edge_numba import (
            prepared_objective as objective,
            prepare_mixture_scales as prepare,
        )
    else:
        from validation.fast_search.positive_mixture_probe.kernel import (
            objective,
            prepare,
        )
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    left = (np.array([[1.0, 0, 0, 0]]), np.array([[1.0, 0, 0, 0]]))
    right = (np.array([[0.0, 1, 0, 0]]), np.array([[0.0, 1, 0, 0]]))
    scales = (np.array([0.0]), np.array([-1000.0]))
    rates, weights = np.array([0.0, 1.0]), np.array([0.5, 0.5])
    args = (
        left,
        right,
        scales,
        rates,
        weights,
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
        np.array([1]),
        np.array([False]),
        1,
    )
    prepared = prepare(scales, weights)
    assert prepared[1][1, 0] == 0
    old, new = reference(0.1, *args), objective(0.1, *args, *prepared)
    assert np.isfinite(new)
    assert new == old
