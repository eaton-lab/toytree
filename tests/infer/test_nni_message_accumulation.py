"""Compiled directional messages agree with independent NumPy construction."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.nni_message_accumulation.reference')._message

pytest.importorskip("numba")

@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("rates", ["constant", "invariant", "gamma"])
def test_messages_scores_and_gradients(family, rates, monkeypatch):
    """Compare all directed edges and local proposals without mutating inputs."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numpy")
    opts = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        opts["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **opts)
    mixture = {
        "constant": None,
        "invariant": toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        "gamma": toytree.infer.SiteRateMixture.discrete_gamma(0.7),
    }[rates]
    tree = toytree.tree("(((a:0,b:1e-12):.2,c:3):.3,d:.1,e:10);")
    aln = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-"
    )
    before, sequences = tree.write(), aln.to_dict()
    actual = EdgeLikelihoodCache(
        tree, aln, model, rate_mixture=mixture, backend="numba"
    )
    with monkeypatch.context() as patch:
        patch.setattr(EdgeLikelihoodCache, "_message", reference)
        expected = EdgeLikelihoodCache(
            tree, aln, model, rate_mixture=mixture, backend="numba"
        )
    for edge, (values, scales) in actual.messages.items():
        np.testing.assert_allclose(
            values, expected.messages[edge][0], atol=1e-14, rtol=1e-13
        )
        np.testing.assert_allclose(
            scales, expected.messages[edge][1], atol=1e-14, rtol=1e-13
        )
    context = _SequencePruning(tree, aln, model, "likelihood", mixture)
    site = context.evaluate(np.array([n.dist for n in tree]))[0]
    for u, v in actual.messages:
        np.testing.assert_allclose(
            actual.edge_loglikelihood(u, v), site, atol=1e-7, rtol=0
        )
    for a, b in zip(actual.neighborhoods(), expected.neighborhoods()):
        x = np.maximum(a.start, 0.01)
        av, ag = a.evaluate(x)
        bv, bg = b.evaluate(x)
        np.testing.assert_allclose(av, bv, atol=1e-7, rtol=0)
        np.testing.assert_allclose(ag, bg, atol=1e-7, rtol=0)
    assert tree.write() == before and aln.to_dict() == sequences


@pytest.mark.parametrize("shape", ["balanced", "ladder"])
def test_large_messages(shape, monkeypatch):
    """Keep scaling stable across long directional chains and branching trees."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numpy")
    tree = (
        toytree.rtree.baltree(64) if shape == "balanced" else toytree.rtree.imbtree(64)
    ).unroot()
    for node in tree:
        node._dist = 0.01 + node.idx / 1000
    tree._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    aln = tree.pcm.simulate_sequence_alignment(
        200, model=model, seed=3, return_type="alignment"
    )
    compiled = EdgeLikelihoodCache(tree, aln, model, backend="numba")
    numpy = EdgeLikelihoodCache(tree, aln, model, backend="numpy")
    for edge in compiled.messages:
        for a, b in zip(compiled.messages[edge], numpy.messages[edge]):
            np.testing.assert_allclose(a, b, atol=1e-12, rtol=1e-12)


def test_impossible_and_unknown_patterns(monkeypatch):
    """Preserve zero probability and fully missing patterns at zero edge lengths."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("((a:0,b:0):0,c:0,d:0);")
    aln = toytree.Alignment.from_string(">a\nAN\n>b\nCN\n>c\nAN\n>d\nAN")
    compiled = EdgeLikelihoodCache(tree, aln, backend="numba")
    numpy = EdgeLikelihoodCache(tree, aln, backend="numpy")
    for edge in compiled.messages:
        a = compiled.edge_loglikelihood(*edge)
        b = numpy.edge_loglikelihood(*edge)
        np.testing.assert_array_equal(a, b)
        assert not np.isnan(a).any()
        assert np.isneginf(a).sum() == 1
