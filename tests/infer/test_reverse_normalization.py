"""Differential reverse-pruning checks, including all IUPAC ambiguity sets."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

candidate = pytest.importorskip("toytree.infer.src.likelihood._sequence_pruning_numba")
reference = pytest.importorskip("validation.scalar_reverse.reference")


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
@pytest.mark.parametrize(
    "mixture", [None, toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])]
)
def test_reverse_model_gradients(monkeypatch, family, ambiguity, mixture):
    """Require exact likelihoods and tightly matching branch/model gradients."""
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
    selected = (
        ()
        if family == "JC69"
        else ("kappa",)
        if family == "K80"
        else ("base_frequencies",)
    )
    coordinates = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
    derivatives = coordinates.derivatives(coordinates.starts) if selected else None
    for gradient in (False, True):
        context._workspace.reverse = reference.reverse
        expected = context.evaluate(
            lengths, gradient, derivatives if gradient else None
        )
        expected_model = (
            None if context.model_scores is None else context.model_scores.copy()
        )
        context._workspace.reverse = candidate.reverse
        result = context.evaluate(lengths, gradient, derivatives if gradient else None)
        np.testing.assert_array_equal(expected[0], result[0])
        if gradient:
            np.testing.assert_allclose(expected[1], result[1], rtol=1e-12, atol=1e-10)
            if expected_model is not None:
                np.testing.assert_allclose(
                    expected_model, context.model_scores, rtol=1e-12, atol=1e-10
                )


def test_subnormal_normalization():
    """Retain direct division when a reciprocal would overflow."""
    partials = np.ones((3, 4, 4))
    contributions = np.ones_like(partials)
    contributions[:, :, 0] = 0
    transitions = np.repeat(np.eye(4)[None], 2, axis=0)
    derivatives = np.zeros_like(transitions)
    offsets = np.array([0, 0, 0, 2])
    children = np.array([0, 1])
    pi = np.array([1.0, 1e-309, 1e-309, 1e-309])
    args = (
        partials,
        contributions,
        transitions,
        derivatives,
        offsets,
        children,
        pi,
        np.ones(4),
        np.zeros(4, dtype=bool),
    )
    results = []
    for kernel in (reference.reverse, candidate.reverse):
        results.append(
            kernel(
                *args,
                np.empty_like(partials),
                np.empty((2, 4, 4)),
                np.empty((4, 4)),
                False,
            )[0]
        )
    np.testing.assert_array_equal(results[0], results[1])
    assert np.isfinite(results[1]).all()
