"""Check the shared central-edge adjoint against the preceding local kernel."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.local_products import candidate, reference


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
@pytest.mark.parametrize(
    "mixture",
    [
        None,
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4),
    ],
)
def test_adjoint(family, ambiguity, mixture):
    """Compare all neighborhood orientations with unknowns and short branches."""
    tree = toytree.tree("((a:1e-12,b:.2):.05,(c:.15,d:2):.3,e:.2);")
    rng = np.random.default_rng(12)
    alignment = toytree.Alignment(
        rng.choice(list("ACGTRYSWKMBDHVN?-."), (5, 400)), names=list("abcde")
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
        tree, alignment, model, ambiguity, mixture, backend="numba"
    )
    for local in cache.neighborhoods():
        for factor in (1.0, 1e-6, 10.0):
            lengths = local.start * factor
            cache._kernel = reference.local
            expected = local.evaluate(lengths)
            cache._kernel = candidate.local
            actual = local.evaluate(lengths)
            np.testing.assert_array_equal(actual[0], expected[0])
            np.testing.assert_allclose(actual[1], expected[1], rtol=1e-12, atol=1e-10)
