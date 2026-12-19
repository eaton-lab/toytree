"""Local proposal changes must retain independently checked quartet scores."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration


@pytest.mark.parametrize("mixture", ["constant", "gamma", "invariant"])
@pytest.mark.parametrize("scale", [0.0, 1e-12, 0.1, 5.0])
def test_fisher_proposal_scores_and_bounds(mixture, scale):
    """Check finite score reports and ownership at zero and ordinary boundaries."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_local_numba import refine as old
    from validation.fast_search.hot_fisher.refine import refine

    tree = toytree.rtree.unittree(8, seed=13).unroot()
    for node in tree[:-1]:
        node._dist *= scale
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mixture == "gamma"
        else toytree.infer.SiteRateMixture([0, 1], [0.2, 0.8])
        if mixture == "invariant"
        else None
    )
    # Ambiguous observations allow finite zero-length boundary evaluations.
    alignment = {
        name: "ARN?ACGT" if scale else "ARN?AAAA" for name in tree.get_tip_labels()
    }
    with search_configuration(SearchConfig(nni_backend="numba")):
        cache = EdgeLikelihoodCache(tree, alignment, model, rate_mixture=rates)
    locals_ = list(cache.neighborhoods())
    first = locals_[0]
    incumbent = float(cache.edge_loglikelihood(first.u, first.v) @ cache.counts)
    constants = (
        np.asarray(cache.mixture.rates),
        np.asarray(cache.mixture.weights),
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
        model._q,
        model._q @ model._q,
        cache.counts,
        cache.unknown,
        cache.nsites,
    )
    before = tree.write()
    for proposal in locals_:
        args = (
            tuple(proposal.sides),
            proposal.logs,
            np.array(proposal.order),
            proposal.start,
            10.0,
            incumbent,
            constants,
        )
        reference = old(*args)
        lengths, score, calls, status, sweeps = refine(*args)
        assert status == 0
        assert (
            np.isfinite(lengths).all()
            and (lengths >= 0).all()
            and (lengths <= 10).all()
        )
        independent = proposal.evaluate(lengths, False)[0]
        np.testing.assert_allclose(score, independent, atol=1e-7, rtol=0)
        if reference[1] > incumbent + 1e-6:
            assert score > incumbent + 1e-6
    assert tree.write() == before
