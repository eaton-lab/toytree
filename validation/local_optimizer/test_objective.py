"""Independent local likelihood/gradient checks for the experimental callback."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.local_optimizer.kernel import objective
from validation.local_optimizer.probe import prepare


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "mixture",
    [
        None,
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4),
    ],
)
def test_objective(family, mixture):
    """Compare every orientation with NumPy calculations, including ambiguity."""
    tree = toytree.tree("((a:1e-10,b:.2):.05,(c:.15,d:2):.3,e:.2);")
    rng = np.random.default_rng(19)
    alignment = toytree.Alignment(
        rng.choice(list("ACGTRYSWKMBDHVN?-."), (5, 300)), names=list("abcde")
    )
    options = (
        {}
        if family in ("JC69", "K80")
        else dict(base_frequencies=[0.3, 0.2, 0.15, 0.35])
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    cache = EdgeLikelihoodCache(
        tree, alignment, model, "likelihood", mixture, backend="numpy"
    )
    for proposal in cache.neighborhoods():
        expected = proposal.evaluate(proposal.start)
        actual = objective(proposal.start, prepare(proposal))
        np.testing.assert_allclose(
            actual[0], -expected[0] / cache.nsites, rtol=0, atol=1e-11
        )
        np.testing.assert_allclose(
            actual[1], -expected[1] / cache.nsites, rtol=1e-8, atol=1e-8
        )
