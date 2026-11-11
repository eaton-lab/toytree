"""Compiled full-pruning workspaces retain numerical and buffer contracts."""

import builtins

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood import sequence_tree
from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.pruning_workspace.reference')


@pytest.mark.parametrize(
    "newick",
    [
        "((a:.1,b:0):.02,c:.3,d:1);",
        "(((a:.1):.2,b:.2):.1,(c:.01,d:2):.5):3;",
        "(a:.2,b:.4,c:.3,d:.1);",
        "a;",
        "(a:.1,b:.2);",
    ],
)
@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
@pytest.mark.parametrize(
    "mixture",
    [
        None,
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.7),
    ],
)
def test_reference_and_reused_buffers(monkeypatch, newick, family, ambiguity, mixture):
    """Compare branches/model scores and poison every reused scratch array."""
    pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    tree = toytree.tree(newick)
    alignment = toytree.Alignment.from_string(
        ">a\nARN-ACGT\n>b\nGR?.ACTT\n>c\nTTN?ACGT\n>d\nCY-.ACGA\n"
    )
    alignment = alignment.select_taxa(tree.get_tip_labels())
    options = (
        {}
        if family in ("JC69", "K80")
        else {"base_frequencies": [0.3, 0.15, 0.2, 0.35]}
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    selected = (
        ()
        if family == "JC69"
        else (
            ("kappa",)
            if family == "K80"
            else ("exchangeabilities", "base_frequencies")
            if family == "GTR"
            else ("base_frequencies",)
            if family == "F81"
            else ("kappa", "base_frequencies")
        )
    )
    coordinates = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
    derivatives = coordinates.derivatives(coordinates.starts) if selected else None
    old = reference._SequencePruning(tree, alignment, model, ambiguity, mixture)
    new = sequence_tree._SequencePruning(tree, alignment, model, ambiguity, mixture)
    workspace = new._workspace
    lengths = np.array([n.dist for n in tree])
    original = tree.write()
    for factor in (1, 0.8, 1.2):
        values = lengths * factor
        if workspace.outside is not None:
            for buffer in (workspace.outside, workspace.prefix, workspace.suffix):
                buffer.fill(np.nan)
            new._partials[tree.ntips :].fill(np.nan)
            new._logscale.fill(np.nan)
            new._contributions.fill(np.nan)
        expected, eg = old.evaluate(values, True, derivatives)
        actual, ag = new.evaluate(values, True, derivatives)
        np.testing.assert_allclose(actual, expected, atol=1e-11, rtol=0)
        np.testing.assert_allclose(ag, eg, atol=1e-7, rtol=1e-6)
        if derivatives is not None:
            np.testing.assert_allclose(
                new.model_scores, old.model_scores, atol=1e-7, rtol=1e-6
            )
        addresses = [
            id(x) for x in (workspace.outside, workspace.prefix, workspace.suffix)
        ]
        new.evaluate(values, True)
        assert addresses == [
            id(x) for x in (workspace.outside, workspace.prefix, workspace.suffix)
        ]
        assert tree.write() == original
    # Force the two-pass rate-mixture path as well as captured forward states.
    monkeypatch.setattr(sequence_tree, "_FORWARD_CACHE_BYTES", 0)
    monkeypatch.setattr(reference, "_FORWARD_CACHE_BYTES", 0)
    expected, eg = old.evaluate(lengths, True, derivatives)
    actual, ag = new.evaluate(lengths, True, derivatives)
    np.testing.assert_allclose(actual, expected, atol=1e-11, rtol=0)
    np.testing.assert_allclose(ag, eg, atol=1e-7, rtol=1e-6)


def test_fixed_edge_probes_and_model_changes(monkeypatch):
    """Verification must consume current forward partials, never stale buffers."""
    pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    tree = toytree.tree("((a:.1,b:.2):.1,c:.3,d:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGR\n>b\nAGGT\n>c\nTCGT\n>d\nTCGA\n"
    )
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    ctx = sequence_tree._SequencePruning(tree, alignment, model, "likelihood")
    lengths = np.array([n.dist for n in tree])
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    for kappa in (2, 5, 1):
        ctx.model = toytree.infer.NucleotideModel(
            "HKY85", kappa=kappa, base_frequencies=[0.3, 0.2, 0.2, 0.3]
        )
        ctx._partials[tree.ntips :].fill(np.nan)
        ctx._logscale.fill(np.nan)
        probes = FixedEdgeLikelihood(ctx, lengths, groups)
        ref = reference._SequencePruning(tree, alignment, ctx.model, "likelihood")
        for i, (_, indices) in enumerate(groups):
            values = lengths.copy()
            values[indices] *= 1.1
            np.testing.assert_allclose(
                probes.evaluate(i, values[indices].sum()),
                ref.evaluate(values)[0],
                atol=1e-11,
                rtol=0,
            )


def test_backend_selection_and_absent_dependency(monkeypatch):
    """Default inputs work without importing Numba; explicit absence is clear."""
    tree = toytree.tree("(a:.1,b:.1);")
    alignment = toytree.Alignment.from_string(">a\nAC\n>b\nAT\n")
    original = builtins.__import__

    def missing(name, *args, **kwargs):
        if name.endswith(("_sequence_pruning_numba", "_sequence_pruning_simd_numba")):
            raise ImportError("injected absent optional compiler")
        return original(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", missing)
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numpy")
    assert np.isfinite(toytree.infer.sequence_tree_loglikelihood(tree, alignment))
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    with pytest.raises(ToytreeError, match="acceleration"):
        toytree.infer.sequence_tree_loglikelihood(tree, alignment)
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "unknown")
    with pytest.raises(ToytreeError, match="TOYTREE_PRUNING_BACKEND"):
        toytree.infer.sequence_tree_loglikelihood(tree, alignment)
