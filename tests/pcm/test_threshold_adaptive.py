"""Independent targets and explicit resource failure for adaptive pruning."""

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.special import logsumexp
from scipy.stats import norm

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold import _threshold_adaptive as adaptive
from validation.pcm_inference.research.threshold._threshold_pruning import (
    prune_threshold,
)
from validation.pcm_inference.threshold_pruning_study import reference_cases
from validation.pcm_inference.threshold_references import star_root_moments

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def _model():
    return ThresholdTreeModel(
        toytree.tree("((a:.3,b:.5):.4,c:1.2);"),
        pd.Series({"a": 0, "b": 1, "c": 2}),
        3,
        thresholds=[0, 0.8],
        priors=dict(root_mean=0.2, root_sd=1.3),
    )


@pytest.mark.parametrize("case", reference_cases(), ids=lambda c: c["id"])
def test_adaptive_matches_independent_r_rectangles(case):
    """Keep root, categories, missing/internal observations and zero edges matched."""
    model = ThresholdTreeModel(
        toytree.tree(case["newick"]),
        pd.Series(case["observed"], dtype=float),
        len(case["labels"]),
        thresholds=case["truth_cuts"],
        priors=case["priors"],
        root_state=case["root_fixed"],
    )
    study = adaptive.adaptive_prune_threshold(model)
    assert study["stable"] and study["status"] == "converged"
    fit = study["result"]
    assert np.exp(fit.log_likelihood) == pytest.approx(
        case["reference_probability"],
        abs=2e-9,
        rel=0,
    )
    for node, state, expected in case["reference_posteriors"]:
        assert fit.ancestral.loc[node, "probabilities"][state] == pytest.approx(
            expected,
            abs=2e-7,
            rel=0,
        )
    assert study["evaluations"].domain_resolved.sum() >= 2


def test_star_moments_against_independent_scalar_integral():
    """Validate liability moments separately from categorical probabilities."""
    model = ThresholdTreeModel(
        toytree.tree("(a:.2,b:.7,c:1.4);"),
        pd.Series({"a": 0, "b": 1, "c": 2}),
        3,
        thresholds=[0, 0.8],
        priors=dict(root_mean=0.3, root_sd=1.2),
    )
    study = adaptive.adaptive_prune_threshold(model)
    reference = star_root_moments(
        [0.2, 0.7, 1.4], [0, 1, 2], [0, 0.8], root_mean=0.3, root_sd=1.2
    )
    assert study["stable"]
    row = study["result"].ancestral.iloc[0]
    assert row["mean"] == pytest.approx(reference["mean"], abs=1e-6)
    assert row["sd"] ** 2 == pytest.approx(reference["variance"], abs=1e-6)


@pytest.mark.parametrize("block", [1, 17])
def test_banded_integral_against_explicit_dense_matrix(block):
    """Check both integration orientations without reusing production kernels."""
    source = np.linspace(-12, 12, 301)
    target = np.linspace(-3, 3, 47)
    values = -np.square(source) / 20 + np.log(source[1] - source[0])
    duration = 0.3
    kernel = norm.logpdf(source[None, :], loc=target[:, None], scale=np.sqrt(duration))
    expected = logsumexp(kernel + values[None, :], axis=1)
    rule = adaptive._CompositeRule(
        panel_width=4, radius=8, deadline=np.inf, max_memory_mb=10
    )
    actual = rule.up(target, source, duration, values, block)
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        rule.down(source, target, duration, values, block), expected, atol=1e-12, rtol=0
    )
    assert rule.pairs < rule.dense_pairs / 2


def test_composite_banded_and_dense_pruning_agree():
    """Density grids and summaries agree when Gaussian bands are disabled."""
    fits = []
    for sparse in (False, True):
        rule = adaptive._CompositeRule(
            panel_width=4, radius=9, deadline=np.inf, max_memory_mb=10, sparse=sparse
        )
        fits.append(
            prune_threshold(
                _model(), order=16, tail_sd=9, block_size=16, _quadrature=rule
            )
        )
    a, b = fits
    assert a.log_likelihood == pytest.approx(b.log_likelihood, abs=1e-12)
    np.testing.assert_allclose(
        a.ancestral[["mean", "sd"]], b.ancestral[["mean", "sd"]], atol=1e-12, rtol=0
    )
    for g in a.grids:
        bulk = a.log_densities[g] > -15
        np.testing.assert_allclose(
            a.log_densities[g][bulk], b.log_densities[g][bulk], atol=1e-10, rtol=0
        )


def test_possible_rare_internal_observation_expands_gaussian_band():
    """An initial zero numerical mass must trigger expansion, not impossibility."""
    tree = toytree.tree("((a:.4,b:.5):.1,c:.9);")
    model = ThresholdTreeModel(
        tree, pd.Series({3: 2, 4: 0}), 3, thresholds=[0, 3], priors=dict(root_sd=1.0)
    )
    study = adaptive.adaptive_prune_threshold(model, max_evaluations=24)
    expected = quad(
        lambda x: norm.pdf(x) * norm.sf((3 - x) / np.sqrt(0.1)),
        -np.inf,
        0,
        epsabs=1e-80,
        epsrel=1e-10,
    )[0]
    assert study["stable"], study["evaluations"].to_string()
    assert study["evaluations"].error.notna().any()
    assert study["result"].log_likelihood == pytest.approx(np.log(expected), abs=1e-6)


@pytest.mark.parametrize("units", [1e-6, 1e6])
def test_adaptive_unit_equivariance(units):
    """Changing branch and liability units preserves evidence and category order."""
    expected = adaptive.adaptive_prune_threshold(_model())
    model = _model()
    for node in model.tree[:-1]:
        node._dist *= units
    model.tree._update()
    scale = np.sqrt(units)
    changed = ThresholdTreeModel(
        model.tree,
        pd.Series({"a": 0, "b": 1, "c": 2}),
        3,
        thresholds=[0, 0.8 * scale],
        priors=dict(root_mean=0.2 * scale, root_sd=1.3 * scale),
    )
    actual = adaptive.adaptive_prune_threshold(changed)
    assert expected["stable"] and actual["stable"]
    assert actual["result"].log_likelihood == pytest.approx(
        expected["result"].log_likelihood,
        abs=1e-10,
    )
    np.testing.assert_allclose(
        actual["result"].ancestral[["mean", "sd"]] / scale,
        expected["result"].ancestral[["mean", "sd"]],
        atol=1e-10,
        rtol=0,
    )


@pytest.mark.parametrize(
    "controls,reason",
    [
        ({"max_evaluations": 1}, "max_evaluations"),
        ({"max_points": 4}, "max_points"),
        ({"max_memory_mb": 0.001}, "max_memory_mb"),
        ({"max_seconds": 1e-12}, "max_seconds"),
        ({"max_tail_sd": 8.1}, "max_tail_sd"),
        ({"initial_order": 4, "max_order": 5, "loglik_tolerance": 1e-14}, "max_order"),
    ],
)
def test_explicit_budgets_never_report_convergence(controls, reason):
    """Retain an actionable stop reason, with the last completed result if any."""
    study = adaptive.adaptive_prune_threshold(_model(), **controls)
    assert not study["stable"]
    assert study["status"] == "budget_exhausted"
    assert reason in study["reason"]
    if study["result"] is not None:
        assert study["result"].diagnostics["stable"] is False


def test_positive_short_edge_preserved_at_point_budget():
    """A tiny edge is neither contracted nor approximated by renormalization."""
    model = ThresholdTreeModel(
        toytree.tree("((a:.3,b:.5):1e-12,c:1.2);"),
        pd.Series({"a": 0, "b": 1, "c": 2}),
        3,
        thresholds=[0, 0.8],
    )
    assert model.ngroups == model.tree.nnodes
    study = adaptive.adaptive_prune_threshold(model, max_points=1000)
    assert not study["stable"] and "max_points" in study["reason"]
    assert model.incoming_time.min() == 0  # root, not an altered internal edge
    assert 1e-12 in model.incoming_time


@pytest.mark.parametrize(
    "controls",
    [
        {"initial_order": True},
        {"initial_order": 3},
        {"max_order": 6},
        {"panel_width": 0},
        {"max_seconds": np.nan},
        {"max_memory_mb": -1},
        {"max_points": 2.5},
        {"tail_tolerance": 0},
        {"initial_tail_sd": 64},
    ],
)
def test_invalid_controls_raise_before_evaluation(controls):
    """Reject invalid requests independently of numerical failure diagnostics."""
    with pytest.raises(ToytreeError):
        adaptive.adaptive_prune_threshold(_model(), **controls)


def test_ancestral_density_against_independent_gaussian_conditioning():
    """Validate the returned density grids, not just normalized category tuples."""
    tree = toytree.tree("((a:.4,b:.8):.3,(c:.5,d:1.1):.7);")
    model = ThresholdTreeModel(
        tree,
        pd.Series({"a": 1}),
        2,
        thresholds=[0],
        priors=dict(root_mean=0.3, root_sd=1.2),
    )
    study = adaptive.adaptive_prune_threshold(model)
    assert study["stable"]
    fit = study["result"]
    paths = [{n.idx for n in [node, *node.get_ancestors()] if n.up} for node in tree]
    covariance = np.array(
        [[1.2**2 + sum(tree[e].dist for e in a & b) for b in paths] for a in paths]
    )
    vy = covariance[0, 0]
    evidence = norm.logcdf(0.3 / np.sqrt(vy))
    for nodeidx in fit.ancestral.index:
        vx, cross = covariance[nodeidx, nodeidx], covariance[nodeidx, 0]
        group = fit.node_groups[nodeidx]
        x = fit.grids[group]
        expected = (
            norm.logpdf(x, 0.3, np.sqrt(vx))
            + norm.logcdf((0.3 + cross / vx * (x - 0.3)) / np.sqrt(vy - cross**2 / vx))
            - evidence
        )
        bulk = abs((x - 0.3) / np.sqrt(vx)) <= 4
        np.testing.assert_allclose(
            fit.log_densities[group][bulk], expected[bulk], atol=1e-6, rtol=0
        )


def test_memory_exhaustion_retains_last_completed_density():
    """A later resource failure preserves the last result with stable=False."""
    first = adaptive.adaptive_prune_threshold(_model(), max_evaluations=1)
    budget = first["evaluations"].estimated_array_mb.iloc[0] * 1.1
    study = adaptive.adaptive_prune_threshold(_model(), max_memory_mb=budget)
    assert study["status"] == "budget_exhausted"
    assert "max_memory_mb" in study["reason"]
    assert study["result"] is not None and study["result"].grids
    assert len(study["evaluations"]) == 2
    assert not study["result"].diagnostics["stable"]


def test_deadline_interrupts_after_grid_preparation(monkeypatch):
    """Check the cooperative deadline inside work, rather than only at entry."""
    import itertools

    ticks = itertools.count()
    monkeypatch.setattr(adaptive.time, "perf_counter", lambda: float(next(ticks)))
    study = adaptive.adaptive_prune_threshold(_model(), max_seconds=8)
    assert study["status"] == "budget_exhausted"
    assert "max_seconds" in study["reason"]
    assert study["evaluations"].estimated_array_mb.iloc[0] > 0


def test_independent_scaled_star_reference_recovers_gaussian_prior():
    """Validate scalar-reference moments and category masses with no information."""
    from validation.pcm_inference.threshold_adaptive_audit import star_reference

    ref = star_reference([0.1, 2.0], [-1, -1], [0, 0.8], mean=0.3, sd=1.2)
    assert ref["log_likelihood"] == pytest.approx(0, abs=1e-11)
    assert ref["mean"] == pytest.approx(0.3, abs=1e-11)
    assert ref["sd"] == pytest.approx(1.2, abs=1e-11)
    expected = np.diff(norm.cdf([-np.inf, 0, 0.8, np.inf], loc=0.3, scale=1.2))
    np.testing.assert_allclose(ref["probabilities"], expected, atol=1e-11, rtol=0)


def test_extremely_rare_fixed_star_has_finite_correct_log_evidence():
    """Analytic terminals stay exact even when observation probability underflows."""
    from validation.pcm_inference.threshold_adaptive_audit import star_reference

    tree = toytree.tree("(a:1,b:1,c:1,d:1);")
    data = pd.Series(2, index=range(4))
    model = ThresholdTreeModel(tree, data, 3, thresholds=[0, 40], root_state=0.0)
    result = adaptive.adaptive_prune_threshold(model)
    ref = star_reference([1.0] * 4, [2] * 4, [0, 40], mean=0.0, sd=0.0)
    assert result["stable"]
    assert result["result"].log_likelihood < -3000
    assert result["result"].log_likelihood == pytest.approx(
        ref["log_likelihood"], abs=1e-10
    )
