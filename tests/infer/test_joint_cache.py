"""Joint verification caches checked against the full-pruning verifier."""

import weakref

import numpy as np
import pandas as pd
import pytest
from test_sequence_tree import model_for

import toytree
from toytree.infer.src.likelihood import sequence_tree as module
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood


@pytest.mark.parametrize("name", ["K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("gamma", [False, True])
@pytest.mark.parametrize("rooted", [False, True])
def test_joint_fit_full_pruning_reference(monkeypatch, name, gamma, rooted):
    """Keep fitted models, lengths, checks, and rescored likelihoods equivalent."""
    tree = toytree.tree("((a:.1,b:.15):.08,c:.2,(d:.12,e:.18):.1);")
    if rooted:
        tree = tree.root("a", root_dist=0.025)
    tree.treenode._dist = 2.0
    original = tree.write()
    model = model_for(name)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
    alignment = tree.pcm.simulate_sequence_alignment(
        400, model=model, rate_mixture=mixture, seed=37, return_type="alignment"
    )
    options = dict(
        model=model,
        rate_mixture=mixture,
        fit_alpha=gamma,
        full=True,
        fit_parameters=("base_frequencies",)
        if name == "F81"
        else (
            ("exchangeabilities", "base_frequencies")
            if name == "GTR"
            else (("kappa",) if name == "K80" else ("kappa", "base_frequencies"))
        ),
    )
    cached = module.fit_sequence_tree(tree, alignment, **options)
    original_joint_fit = module.joint_fit

    def full(*args, **kwargs):
        kwargs["probe_factory"] = None
        return original_joint_fit(*args, **kwargs)

    monkeypatch.setattr(module, "joint_fit", full)
    reference = module.fit_sequence_tree(tree, alignment, **options)
    assert tree.write() == original
    assert cached["tree"].write() == reference["tree"].write()
    assert cached["log_likelihood"] == reference["log_likelihood"]
    pd.testing.assert_frame_equal(cached["parameters"], reference["parameters"])
    pd.testing.assert_frame_equal(cached["edges"], reference["edges"])
    left = cached["solver"]["verification"]
    right = reference["solver"]["verification"]
    assert left["branch_probe_backend"] == "cached"
    assert right["branch_probe_backend"] == "full"
    assert left["reasons"] == right["reasons"] == []
    assert left["projected_gradient"] == right["projected_gradient"]
    for a, b in zip(left["coordinates"], right["coordinates"]):
        assert a["converged"] == b["converged"]
        assert a["stencil"] == b["stencil"]
        assert a["tolerance"] == b["tolerance"]
        np.testing.assert_allclose(a["estimate"], b["estimate"], atol=1e-7, rtol=0)
    score = toytree.infer.sequence_tree_loglikelihood(
        cached["tree"],
        alignment,
        model=cached["fitted_model"],
        rate_mixture=cached["rate_mixture"],
    )
    assert score == pytest.approx(cached["log_likelihood"], abs=1e-7)


def test_cache_model_restored_after_parameter_probes(monkeypatch):
    """Every cache belongs to one fitted start, even with grouped basal edges."""
    calls = []
    instances = []

    class CheckedCache(FixedEdgeLikelihood):
        """Check identity as well as parameter equality after full probes."""

        def __init__(self, *args, **kwargs):
            assert all(ref() is None for ref in instances)
            super().__init__(*args, **kwargs)
            instances.append(weakref.ref(self))

        def objective(self, group, length):
            assert self.context.model is self.model
            assert self.context.rate_mixture is self.mixture
            calls.append((id(self), len(self.groups[group][1])))
            return super().objective(group, length)

    monkeypatch.setattr(module, "FixedEdgeLikelihood", CheckedCache)
    tree = toytree.tree("(((a:.1):.03,b:.12):.08,(c:.15,d:.2):.12):2;")
    model = model_for("HKY85")
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)
    alignment = tree.pcm.simulate_sequence_alignment(
        300, model=model, rate_mixture=mixture, seed=18, return_type="alignment"
    )
    fit = module.fit_sequence_tree(
        tree,
        alignment,
        model=model,
        rate_mixture=mixture,
        fit_alpha=True,
        fit_parameters=("kappa", "base_frequencies"),
        full=True,
    )
    assert fit["solver"]["verification"]["passed"]
    assert any(size > 1 for _, size in calls)
    assert len(fit["solver"]["attempts"]) == 2
    assert len(instances) == 2 and all(ref() is None for ref in instances)


def test_bad_joint_cache_rejected(monkeypatch):
    """Caching cannot bypass independent derivative agreement."""

    class BadCache(FixedEdgeLikelihood):
        """Inject a slope inconsistent with the independently computed score."""

        def objective(self, group, length):
            return super().objective(group, length) + 0.1 * length

    monkeypatch.setattr(module, "FixedEdgeLikelihood", BadCache)
    tree = toytree.rtree.baltree(6, treeheight=0.4).unroot()
    alignment = tree.pcm.simulate_sequence_alignment(300, seed=17)
    with pytest.raises(toytree.utils.ToytreeError) as caught:
        module.fit_sequence_tree(
            tree,
            alignment,
            model=model_for("HKY85"),
            fit_parameters=("kappa",),
        )
    assert all(
        "derivative_disagreement" in attempt["reasons"]
        for attempt in caught.value.diagnostics["attempts"]
    )


def test_constant_cache_error_rejected(monkeypatch):
    """A constant error can preserve slopes but must fail baseline agreement."""

    class OffsetCache(FixedEdgeLikelihood):
        """Inject an offset that a centered derivative would cancel."""

        def objective(self, group, length):
            return super().objective(group, length) + 0.01

    monkeypatch.setattr(module, "FixedEdgeLikelihood", OffsetCache)
    tree = toytree.rtree.baltree(6, treeheight=0.4).unroot()
    alignment = tree.pcm.simulate_sequence_alignment(300, seed=17)
    with pytest.raises(toytree.utils.ToytreeError) as caught:
        module.fit_sequence_tree(
            tree,
            alignment,
            model=model_for("HKY85"),
            fit_parameters=("kappa",),
        )
    assert all(
        "cached_likelihood_disagreement" in attempt["reasons"]
        for attempt in caught.value.diagnostics["attempts"]
    )
