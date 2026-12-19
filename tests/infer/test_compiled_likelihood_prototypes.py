"""Optional prototypes must agree before they can be considered for production."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.compiled_likelihood.adapters import (
    REFERENCE_CATEGORY,
    REFERENCE_LOCAL,
    backend,
    transitions,
)

pytest.importorskip("numba")


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "mixture", [None, toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])]
)
@pytest.mark.parametrize("ambiguity", ["likelihood", "missing"])
def test_models(family, mixture, ambiguity):
    """Compare the optional routes with reference models and observations."""
    options = (
        {}
        if family in ("JC69", "K80")
        else {"base_frequencies": [0.3, 0.2, 0.15, 0.35]}
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    tree = toytree.tree("((a:.00000001,b:.2):.05,(c:.15,d:.1):.3,e:.2);")
    alignment = toytree.Alignment(
        dict(a="ACGTNRYAA", b="ATGTNAYAA", c="GCGTNRCAA", d="GCTTNGCAA", e="GCTANRCAA")
    )
    context = _SequencePruning(tree, alignment, model, ambiguity, mixture)
    lengths = np.array([n.dist for n in tree])
    expected = context.evaluate(lengths, True)
    cache = EdgeLikelihoodCache(tree, alignment, model, ambiguity, mixture)
    neighbors = list(cache.neighborhoods())
    expected_local = [x.evaluate(x.start) for x in neighbors]
    for mode in ("batch", "pruning", "local", "combined"):
        with backend(mode):
            actual = context.evaluate(lengths, True)
            assert_allclose(actual[0], expected[0], rtol=0, atol=1e-11)
            assert_allclose(actual[1], expected[1], rtol=1e-6, atol=2e-7)
            for neighbor, (score, gradient) in zip(neighbors, expected_local):
                result = neighbor.evaluate(neighbor.start)
                assert_allclose(result[0], score, rtol=0, atol=1e-11)
                assert_allclose(result[1], gradient, rtol=1e-6, atol=2e-7)
    assert LocalNNI.evaluate is REFERENCE_LOCAL
    assert _SequencePruning._evaluate_category is REFERENCE_CATEGORY


@pytest.mark.parametrize(
    "newick",
    ["(a:0,b:0,c:0);", "((a:.1,b:.2,c:.3):.2,d:.1);", "(((a:.1):.2,b:.3):.2,c:.4);"],
)
def test_boundaries_and_polytomies(newick):
    """Check zero edges and independent derivatives on nonbinary trees."""
    tree = toytree.tree(newick)
    alignment = toytree.Alignment(
        {name: "ACGN" if i else "ATGN" for i, name in enumerate(tree.get_tip_labels())}
    )
    context = _SequencePruning(tree, alignment, None, "likelihood", None)
    lengths = np.array([n.dist for n in tree])
    expected = context.evaluate(lengths, True)
    with backend("pruning"):
        actual = context.evaluate(lengths, True)
    assert_allclose(actual[0], expected[0], atol=1e-11)
    if expected[1] is None:
        assert actual[1] is None
    else:
        assert_allclose(actual[1], expected[1], atol=2e-7)
        for i in range(tree.nnodes - 1):
            plus, minus = lengths.copy(), lengths.copy()
            plus[i] += 1e-6
            minus[i] -= 1e-6
            finite_difference = (
                context.counts
                @ (context.evaluate(plus)[0] - context.evaluate(minus)[0])
                / 2e-6
            )
            assert_allclose(actual[1][i], finite_difference, atol=2e-7, rtol=1e-6)


def test_batch_checks_and_restoration():
    """Preserve transition checks and restore methods after exceptions."""
    model = toytree.infer.NucleotideModel("JC69")
    lengths = np.array([0.0, 1e-12, 0.1, 10, 1000])
    rates = [0.0, 0.5, 2.0]
    actual = transitions(model, lengths, rates)
    expected = np.array(
        [[model.transition_matrix(t * r) for r in rates] for t in lengths]
    )
    assert_allclose(actual, expected, atol=1e-15)
    for bad in (-1.0, np.inf, np.nan):
        with pytest.raises(toytree.utils.ToytreeError):
            transitions(model, [bad], [1.0])
    with pytest.raises(RuntimeError):
        with backend("combined"):
            raise RuntimeError("probe")
    assert LocalNNI.evaluate is REFERENCE_LOCAL
    assert _SequencePruning._evaluate_category is REFERENCE_CATEGORY


def test_weighted_pruning_and_unknown_patterns():
    """Preserve fractional category counts and exactly unknown site scores."""
    tree = toytree.tree("((a:.01,b:.2):.03,c:.1);")
    alignment = toytree.Alignment.from_string(">a\nACGN\n>b\nATGN\n>c\nTCGN\n")
    context = _SequencePruning(tree, alignment, None, "likelihood", None)
    lengths = np.array([n.dist for n in tree])
    counts = np.arange(len(context.counts), dtype=float) / 3
    expected = context._evaluate_category(lengths, True, pattern_weights=counts)
    with backend("pruning"):
        actual = context._evaluate_category(lengths, True, pattern_weights=counts)
    assert_allclose(actual[0], expected[0], atol=1e-11)
    assert_allclose(actual[1], expected[1], atol=2e-7)
    assert (actual[0][context.unknown] == 0).all()


def test_pruning_refreshes_edge_probe_buffers():
    """Independent edge checks must consume the newly evaluated forward states."""
    from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood

    tree = toytree.tree("((a:.01,b:.2):.03,c:.1,d:.3);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGN\n>b\nATGN\n>c\nTCGN\n>d\nCCGN\n"
    )
    context = _SequencePruning(tree, alignment, None, "likelihood", None)
    lengths = np.array([n.dist for n in tree])
    context.evaluate(lengths)
    expected_partials = context._partials.copy()
    expected_logs = context._logscale.copy()
    # Poison internal storage so a score-correct, state-stale adapter fails.
    context._partials[tree.ntips :] = np.nan
    context._logscale[:] = np.nan
    groups = [(i, [i]) for i in range(tree.nnodes - 1)]
    with backend("pruning"):
        probes = FixedEdgeLikelihood(context, lengths, groups)
        # Backends can normalize at different times. Compare the represented
        # probabilities; poisoned or stale forward buffers must still fail.
        with np.errstate(divide="ignore"):
            represented = np.log(context._partials) + context._logscale[..., None]
            expected = np.log(expected_partials) + expected_logs[..., None]
        assert_allclose(represented, expected, atol=1e-14)
        for i in range(tree.nnodes - 1):
            trial = lengths.copy()
            trial[i] *= 1.3
            with backend("reference"):
                expected = context.evaluate(trial)[0]
            assert_allclose(probes.evaluate(i, trial[i]), expected, atol=1e-11)
