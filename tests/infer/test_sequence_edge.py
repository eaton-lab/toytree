"""Cached group probes checked against complete pruning at every trial."""

import numpy as np
import pandas as pd
import pytest
from test_sequence_tree import model_for

import toytree
from toytree.infer import NucleotideModel, SiteRateMixture
from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning


class FullEdgeLikelihood:
    """Test-only reference: original whole-tree finite-difference calculation."""

    def __init__(self, context, lengths, groups, allocations=None):
        self.context, self.lengths, self.groups = context, lengths.copy(), groups
        self.allocations = allocations

    def evaluate(self, group, length):
        """Prune the original allocated tree at a trial length."""
        lengths = self.lengths.copy()
        indices = self.groups[group][1]
        total = lengths[indices].sum()
        shares = (
            lengths[indices] / total
            if total
            else np.full(len(indices), 1 / len(indices))
        )
        if self.allocations is not None:
            shares = self.allocations[group]
        lengths[indices] = length * shares
        return self.context.evaluate(lengths)[0]

    def objective(self, group, length):
        """Return the original mean negative log likelihood."""
        return (
            -float(self.context.counts @ self.evaluate(group, length))
            / self.context.nsites
        )


@pytest.mark.parametrize("name", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "mixture",
    [None, SiteRateMixture.discrete_gamma(0.7, 4), SiteRateMixture([0, 1], [0.2, 0.8])],
)
@pytest.mark.parametrize("ambiguity", ["likelihood", "missing"])
@pytest.mark.parametrize(
    "newick",
    [
        "((a:.1,b:.2):.3,c:.1):2;",
        "(a:.1,b:.2,c:.3,d:0):4;",
        "((((a:.1):.2,b:0):.3):.1,c:.2):5;",
        "((a:0,b:0):0,c:0);",
        "((a:.1):.2,b:.3);",
    ],
)
def test_group_probes(name, mixture, ambiguity, newick):
    """Compare every trial pattern, including impossible observations."""
    tree = toytree.tree(newick)
    before = tree.write()
    aln = dict(
        zip(tree.get_tip_labels(), ["ARN?ACGT", "GYNNCCGT", "CN-NAGGT", "N.NNTCGT"])
    )
    context = _SequencePruning(tree, aln, model_for(name), ambiguity, mixture)
    lengths = np.array([n.dist for n in tree])
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    cached = FixedEdgeLikelihood(context, lengths, groups)
    full = FullEdgeLikelihood(context, lengths, groups)
    for i, (_, indices) in enumerate(groups):
        for trial in [0, 1e-8, 0.01, lengths[indices].sum(), 0.7, 10]:
            np.testing.assert_allclose(
                cached.evaluate(i, trial),
                full.evaluate(i, trial),
                atol=1e-11,
                rtol=1e-12,
            )
            np.testing.assert_allclose(
                cached.objective(i, trial),
                full.objective(i, trial),
                atol=1e-11,
                rtol=1e-12,
            )
    np.testing.assert_array_equal(lengths, [n.dist for n in tree])
    assert tree.write() == before


@pytest.mark.parametrize(
    "mixture",
    [None, SiteRateMixture.discrete_gamma(0.7, 4), SiteRateMixture([0, 1], [0.2, 0.8])],
)
@pytest.mark.parametrize("shape", ["balanced", "ladder"])
def test_complete_fit_reference(monkeypatch, mixture, shape):
    """Keep complete fits and their edge reports identical."""
    from toytree.infer.src.likelihood import sequence_tree as module

    tree = getattr(toytree.rtree, "baltree" if shape == "balanced" else "imbtree")(
        8, treeheight=0.4
    )
    aln = toytree.pcm.simulate_sequence_alignment(
        tree, 300, seed=17, return_type="alignment"
    )
    cached = module.fit_sequence_tree(tree, aln, rate_mixture=mixture, full=True)
    monkeypatch.setattr(module, "FixedEdgeLikelihood", FullEdgeLikelihood)
    reference = module.fit_sequence_tree(tree, aln, rate_mixture=mixture, full=True)
    assert cached["log_likelihood"] == reference["log_likelihood"]
    assert cached["tree"].write() == reference["tree"].write()
    pd.testing.assert_frame_equal(cached["edges"], reference["edges"])
    assert (
        cached["solver"]["projected_gradient"]
        == reference["solver"]["projected_gradient"]
    )


def test_one_tip_has_no_observable_groups():
    """A singleton creates no fictitious fitted stem."""
    tree = toytree.tree("a:2;")
    context = _SequencePruning(tree, {"a": "ARN"}, NucleotideModel(), "likelihood")
    groups, _ = edge_groups(tree, ["a"])
    cache = FixedEdgeLikelihood(context, np.array([2.0]), groups)
    assert cache.representatives == []


@pytest.mark.parametrize("shape", ["baltree", "imbtree"])
def test_larger_tree_and_tiny_lengths(shape):
    """Keep scaling stable on balanced and ladder trees with near-zero edges."""
    tree = getattr(toytree.rtree, shape)(60, treeheight=0.4).unroot()
    aln = tree.pcm.simulate_sequence_alignment(100, seed=8, return_type="alignment")
    for node in tree[:-1]:
        if node.idx % 7 == 0:
            node._dist = 1e-12
    context = _SequencePruning(
        tree,
        aln,
        model_for("GTR"),
        "likelihood",
        SiteRateMixture.discrete_gamma(0.3, 4),
    )
    lengths = np.array([n.dist for n in tree])
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    cached = FixedEdgeLikelihood(context, lengths, groups)
    full = FullEdgeLikelihood(context, lengths, groups)
    for i in range(0, len(groups), 11):
        for trial in [0, 1e-12, 0.1, 10]:
            np.testing.assert_allclose(
                cached.evaluate(i, trial),
                full.evaluate(i, trial),
                atol=1e-11,
                rtol=1e-12,
            )


def test_cached_values_against_state_enumeration():
    """Check cached probabilities using independent ancestral-state enumeration."""
    from test_sequence_tree import brute

    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    aln = {"a": "ARNA", "b": "GYN-", "c": "CNNG"}
    model = model_for("GTR")
    context = _SequencePruning(tree, aln, model, "likelihood")
    lengths = np.array([n.dist for n in tree])
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    cached = FixedEdgeLikelihood(context, lengths, groups)
    for i, (_, indices) in enumerate(groups):
        for trial in [0, 0.001, 0.8]:
            changed = tree.copy()
            changed[indices[0]]._dist = trial
            np.testing.assert_allclose(
                cached.evaluate(i, trial)[context.inverse],
                brute(changed, aln, model),
                atol=1e-12,
            )


def test_independent_derivative_check_still_rejects(monkeypatch):
    """A faulty cached probe cannot bypass the fitter's derivative check."""
    from toytree.infer.src.likelihood import sequence_tree as module

    class IncorrectProbe(FixedEdgeLikelihood):
        """Inject a deliberately incorrect derivative."""

        def objective(self, group, length):
            """Keep a length-dependent error visible to numerical verification."""
            return super().objective(group, length) + 0.1 * length

    tree = toytree.rtree.baltree(6, treeheight=0.4)
    aln = tree.pcm.simulate_sequence_alignment(300, seed=17, return_type="alignment")
    monkeypatch.setattr(module, "FixedEdgeLikelihood", IncorrectProbe)
    with pytest.raises(toytree.utils.ToytreeError, match="gradient verification"):
        module.fit_sequence_tree(tree, aln)


def test_zero_group_retains_original_allocations():
    """At a zero optimum, trial probes still use the input's unequal shares."""
    tree = toytree.tree("(a:0,b:0);")
    context = _SequencePruning(
        tree, {"a": "AC", "b": "GC"}, model_for("GTR"), "likelihood"
    )
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    lengths = np.array([n.dist for n in tree])
    fractions = [np.array([0.01, 0.99])]
    cache = FixedEdgeLikelihood(context, lengths, groups, fractions)
    expected = lengths.copy()
    expected[groups[0][1]] = 1e-8 * fractions[0]
    np.testing.assert_array_equal(
        cache.evaluate(0, 1e-8), context.evaluate(expected)[0]
    )


@pytest.mark.parametrize("length", [-1.0, np.nan, np.inf])
def test_compiled_probe_invalid_lengths(monkeypatch, length):
    """Keep checked-transition errors instead of silently returning a NaN."""
    pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    context = _SequencePruning(
        tree, {"a": "AC", "b": "GC", "c": "AT"}, model_for("GTR"), "likelihood"
    )
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    cache = FixedEdgeLikelihood(context, np.array([n.dist for n in tree]), groups)
    with pytest.raises(toytree.utils.ToytreeError):
        cache.objective(0, length)


def test_compiled_rare_frequency_probe(monkeypatch):
    """Preserve positive-state accuracy for tiny lengths and rare bases."""
    pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    alignment = {"a": "ACGTARN-", "b": "CCGTNYN-", "c": "TCGTNAN-"}
    model = NucleotideModel(
        "GTR",
        base_frequencies=[1e-8, 0.2, 0.3, 0.5 - 1e-8],
        exchangeabilities=[1, 3, 2, 0.7, 4, 1],
    )
    context = _SequencePruning(
        tree, alignment, model, "likelihood", SiteRateMixture.discrete_gamma(0.7)
    )
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    lengths = np.array([n.dist for n in tree])
    cached = FixedEdgeLikelihood(context, lengths, groups)
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numpy")
    reference = _SequencePruning(
        tree, alignment, model, "likelihood", context.rate_mixture
    )
    full = FullEdgeLikelihood(reference, lengths, groups)
    for group in range(len(groups)):
        for length in (0.0, 1e-12, 1e-8, 0.3, 10.0):
            before = context.evaluations
            value = cached.objective(group, length)
            assert context.evaluations - before == len(context.rate_mixture.rates)
            np.testing.assert_allclose(
                value, full.objective(group, length), rtol=1e-12, atol=1e-11
            )
