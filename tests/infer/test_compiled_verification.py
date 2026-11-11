"""Compiled finite differences retain every reference stopping decision."""

import numpy as np
import pytest


@pytest.mark.parametrize(
    "length,upper,baseline_invalid",
    [
        (0.0, 10.0, False),
        (0.1, 10.0, False),
        (10.0, 10.0, False),
        (0.0, 1e-15, False),
        (0.1, 10.0, True),
    ],
)
@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
def test_compiled_edge_verification_matches_reference(
    length, upper, baseline_invalid, mixture
):
    """Keep bounded stencils, convergence decisions, roundoff, and probe counts."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src._shared._sequence_verification import adaptive_derivative
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    # This unadopted experiment uses the original log-space probe. Compare
    # its exact stopping decisions to that same frozen probe implementation.
    from validation.inference_cleanup.import_snapshot import load_snapshot
    FixedEdgeLikelihood = load_snapshot('validation.fast_search.compiled_edge_cache.reference').FixedEdgeLikelihood
    from validation.fast_search.compiled_verification.probe import run

    tree = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    for node in tree[:-1]:
        node._dist = length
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
    alignment = {name: "ACGTRN-" for name in tree.get_tip_labels()}
    with search_configuration(SearchConfig(pruning_backend="numba")):
        context = _SequencePruning(tree, alignment, model, "likelihood", rates)
    lengths = np.array([n.dist for n in tree], dtype=float)
    groups = [(i, [i]) for i in range(tree.nnodes - 1)]
    cache = FixedEdgeLikelihood(context, lengths, groups)
    values = lengths[:-1]
    bounds = [(0.0, upper)] * len(values)
    for i in range(len(groups)):
        baseline = np.inf if baseline_invalid else cache.objective(i, values[i])
        reference = adaptive_derivative(
            lambda x, jac=False: cache.objective(i, x[i]),
            values,
            i,
            bounds,
            1e-5,
            baseline,
        )
        actual = run(cache, i, values[i], bounds[i], 1e-5, baseline)
        assert actual.keys() == reference.keys()
        for key in actual:
            if isinstance(actual[key], str):
                assert actual[key] == reference[key]
            else:
                np.testing.assert_equal(actual[key], reference[key], err_msg=key)
