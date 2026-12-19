"""Differential tests of the experimental tip lookup, including all IUPAC sets."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.tip_pruning import candidate, reference


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
@pytest.mark.parametrize(
    "mixture", [None, toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])]
)
def test_lookup(monkeypatch, family, ambiguity, mixture):
    """Require exact scores and branch gradients with partial ambiguity."""
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    tree = toytree.tree("((a:0,b:1e-12):.2,(c:1,d:5):.1,e:.2):3;")
    rng = np.random.default_rng(812)
    alignment = toytree.Alignment(
        rng.choice(list("ACGTRYSWKMBDHVN?-."), (5, 500)), names=list("abcde")
    )
    options = (
        {} if family in ("JC69", "K80") else {"base_frequencies": [0.1, 0.2, 0.3, 0.4]}
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    context = _SequencePruning(tree, alignment, model, ambiguity, mixture)
    assert len(context.counts) > 32
    lengths = np.array([n.dist for n in tree])
    for gradient in (False, True):
        context._workspace.forward = reference.forward
        expected = context.evaluate(lengths, gradient)
        codes = np.sum(
            context._partials[: tree.ntips] * np.array([1, 2, 4, 8]), axis=2
        ).astype(np.uint8)
        context._workspace.forward = lambda *args: candidate.forward(*args, codes)
        result = context.evaluate(lengths, gradient)
        np.testing.assert_array_equal(expected[0], result[0])
        if gradient:
            np.testing.assert_array_equal(expected[1], result[1])
