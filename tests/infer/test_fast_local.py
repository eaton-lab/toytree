"""Private fast refinement: numerical accuracy, bounded work, and rollback."""

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("mixture", ["constant", "invariant", "gamma"])
def test_fast_refinement_scores(family, mixture, monkeypatch):
    """Retained proposals match full likelihoods without modifying the source."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_local import refine_local
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-"
    )
    kwargs = (
        {} if family in ("JC69", "K80") else {"base_frequencies": [0.1, 0.2, 0.3, 0.4]}
    )
    if family == "GTR":
        kwargs["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **kwargs)
    rates = (
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
        if mixture == "invariant"
        else toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mixture == "gamma"
        else None
    )
    before = tree.write(dist_formatter="%.17g")
    cache = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=rates, backend="numba"
    )
    for local in cache.neighborhoods():
        start = local.start.copy()
        initial = local.evaluate(start, False)[0]
        for incumbent in (initial - 100, initial + 1e6):
            values, score, sweeps = refine_local(local, 10.0, incumbent)
            assert 1 <= sweeps <= 5
            candidate = cache.materialize(local, values)
            expected = toytree.infer.sequence_tree_loglikelihood(
                candidate, alignment, model=model, rate_mixture=rates
            )
            assert score == pytest.approx(expected, abs=1e-8)
            assert score >= initial - 1e-9
            if incumbent > initial + 100:
                np.testing.assert_array_equal(values, start)
                assert sweeps == 1
            np.testing.assert_array_equal(local.start, start)
    assert tree.write(dist_formatter="%.17g") == before


def test_failed_fast_refinement_charges_work(monkeypatch):
    """Numerical failures preserve actual work and stale-cache rejection."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_fast_local_numba as kernel
    from toytree.infer.src.search._sequence_fast_local import refine_local
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    aln = toytree.Alignment.from_string(">a\nACGT\n>b\nACGT\n>c\nTCGT\n>d\nTCGA")
    cache = EdgeLikelihoodCache(
        tree, aln, toytree.infer.NucleotideModel(), backend="numba"
    )
    local = next(cache.neighborhoods())
    monkeypatch.setattr(
        kernel, "refine", lambda *args: (local.start.copy(), np.nan, 7, 1, 1)
    )
    with pytest.raises(ToytreeError, match="precision"):
        refine_local(local, 10, -100)
    assert local.evaluations == 7
    cache.invalidate()
    with pytest.raises(ToytreeError, match="Stale"):
        refine_local(local, 10, -100)


@pytest.mark.parametrize("length", [0.0, 1e-12, 10.0])
def test_fast_refinement_boundary_lengths(length, monkeypatch):
    """Zero and extreme valid branches retain finite independently checked scores."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_local import refine_local
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    tree = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    for node in tree[:-1]:
        node._dist = length
    tree._update()
    aln = toytree.Alignment.from_string(">a\nACGT\n>b\nACGT\n>c\nACGT\n>d\nACGT")
    model = toytree.infer.NucleotideModel()
    cache = EdgeLikelihoodCache(tree, aln, model, backend="numba")
    local = next(cache.neighborhoods())
    values, score, sweeps = refine_local(local, 10, -1e6)
    assert 1 <= sweeps <= 5 and np.isfinite(score)
    expected = toytree.infer.sequence_tree_loglikelihood(
        cache.materialize(local, values), aln, model=model
    )
    assert score == pytest.approx(expected, abs=1e-8)
