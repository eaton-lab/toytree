"""Independent fixed-edge caches preserve positive-state likelihood probes."""

import numpy as np
import pytest


@pytest.mark.parametrize("shape", ["binary", "ladder", "unary", "star", "single"])
@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
def test_hoisted_fixed_edge_cache(shape, mixture):
    """Retain scaled factors, edge probes, stems, and owned category arrays."""
    pytest.importorskip("numba")
    import toytree
    from validation.fast_search.hoisted_edge_probes.cache import HoistedEdgeLikelihood as FixedEdgeLikelihood
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from toytree.infer.src.likelihood._sequence_edge import (
        FixedEdgeLikelihood as ReferenceCache,
    )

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
