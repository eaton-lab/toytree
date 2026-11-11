"""Independent Gaussian bounds, identical trajectories, and replayable stops."""

import copy

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.special import log_ndtr

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.research.threshold import (
    _threshold_pruning_sampler as sampler,
)
from validation.pcm_inference.research.threshold._threshold_pruning_bounds import (
    ObservationBound,
    observation_log_bound,
)
from validation.pcm_inference.threshold_adaptive_audit import star_reference
from validation.pcm_inference.threshold_pruning_posterior_study import cases, make_model

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def scalar_interval(lower, upper):
    """Independent scaled scalar integral, preserving narrow interval widths."""
    if np.isneginf(lower):
        return float(log_ndtr(upper))
    if np.isposinf(upper):
        return float(log_ndtr(-lower))
    distance = max(lower, -upper, 0)
    width = upper - lower
    value = quad(
        lambda t: np.exp(-0.5 * ((lower + t * width) ** 2 - distance**2)),
        0,
        1,
        epsabs=1e-12,
        epsrel=1e-12,
    )[0]
    return np.log(width) + np.log(value) - 0.5 * np.log(2 * np.pi) - distance**2 / 2


@pytest.mark.parametrize(
    "lower,upper",
    [
        (-np.inf, -20),
        (-3, -2),
        (-0.5, 0.8),
        (0, 1e-14),
        (1, 1 + 1e-12),
        (20, 20.1),
        (20, np.inf),
        (-np.inf, np.inf),
    ],
)
def test_gaussian_envelope_bounds_independent_interval_probability(lower, upper):
    """Every individual envelope is above a separate Normal calculation."""
    geometry = ObservationBound(
        np.array([4]), np.array([1]), np.array([1.0]), 0.0, 1e-12
    )
    actual, witness = observation_log_bound(np.array([lower, upper]), geometry)
    reference = scalar_interval(lower, upper)
    assert np.isfinite(actual) and actual <= 0
    assert actual >= reference - 1e-13
    assert witness == 4


def test_extreme_tails_stay_finite_and_tiny_width_survives_centering():
    """Neither probability underflow nor centering collapse produces exact zero."""
    geometry = ObservationBound(
        np.array([0]), np.array([2]), np.array([1.0]), 0.0, 1e-12
    )
    value, _ = observation_log_bound(np.array([0.0, 1e200]), geometry)
    assert np.isfinite(value) and value < -1e290
    geometry = ObservationBound(
        np.array([0]), np.array([1]), np.array([1.0]), 1.0, 1e-12
    )
    value, _ = observation_log_bound(np.array([0.0, 1e-20]), geometry)
    expected = np.log(1e-20) - 0.5 * np.log(2 * np.pi) - 0.5
    assert value >= expected and value == pytest.approx(expected, abs=1e-8)


def test_correlated_observations_use_minimum_not_product():
    """A large shared root variance makes independent-tip products invalid."""
    model = ThresholdTreeModel(
        toytree.tree("(a:.01,b:.01,c:.01);"),
        pd.Series([2, 2, 2]),
        3,
        priors={"root_mean": 0.0, "root_sd": 3.0},
    )
    cuts = np.array([0.0, 1.0])
    bound, _ = observation_log_bound(cuts, ObservationBound.from_model(model))
    target = star_reference([0.01] * 3, [2] * 3, cuts, mean=0.0, sd=3.0)
    marginal = float(log_ndtr(-1 / np.sqrt(9.01)))
    assert bound >= target["log_likelihood"]
    assert 3 * marginal < target["log_likelihood"] - 1


def test_missing_internal_and_zero_edge_observations():
    """Use all distinct observed liabilities, including contracted ancestors."""
    tree = toytree.tree("((a:0,b:0):.4,c:.8);")
    model = ThresholdTreeModel(tree, pd.Series({0: 2, 1: 2, 4: 0}), 3)
    geometry = ObservationBound.from_model(model)
    assert geometry.groups.size == 2
    bound, group = observation_log_bound(np.array([0.0, 10.0]), geometry)
    assert group == model.node_groups[0] and bound < -10
    missing = ThresholdTreeModel(tree, pd.Series([None] * tree.nnodes), 3)
    assert observation_log_bound(
        np.array([0.0, 10.0]), ObservationBound.from_model(missing)
    ) == (0.0, None)


def test_fixed_root_point_constraint_and_positive_descendant_variance():
    """Only contradictory point mass, including zero tips, has exact zero."""
    model = ThresholdTreeModel(
        toytree.tree("(a:0,b:.2,c:.3);"),
        pd.Series([1, None, 2]),
        3,
        root_state=0.5,
    )
    geometry = ObservationBound.from_model(model)
    bound, group = observation_log_bound(np.array([0.0, 0.2]), geometry)
    assert bound == -np.inf and group == model.root
    bound, group = observation_log_bound(np.array([0.0, 0.8]), geometry)
    assert np.isfinite(bound) and group == model.node_groups[2]


@pytest.mark.parametrize("units", [1e-6, 1e6])
def test_bound_preserves_branch_and_liability_units(units):
    """A Brownian unit change leaves the observation probability bound invariant."""
    model, _ = make_model(cases("one")[0])
    original = observation_log_bound(
        np.array([0.0, 10.0]), ObservationBound.from_model(model)
    )
    tree = model.tree.copy()
    for node in tree[:-1]:
        node._dist *= units
    tree._update()
    scale = np.sqrt(units)
    other = ThresholdTreeModel(
        tree,
        pd.Series([0, 1, 2]),
        3,
        priors={"root_mean": 0.3 * scale, "root_sd": 1.2 * scale},
    )
    scaled = observation_log_bound(
        np.array([0.0, 10.0 * scale]), ObservationBound.from_model(other)
    )
    assert original[0] == pytest.approx(scaled[0], abs=1e-12)
    assert original[1] == scaled[1]


@pytest.mark.parametrize("case", [cases("one")[0], cases("one")[1], cases("multi")[0]])
def test_observation_screen_preserves_the_full_resolved_trajectory(case, monkeypatch):
    """Screening consumes no randomness and preserves proposals and adaptation."""
    model, _ = make_model(case)
    controls = dict(nchains=2, nsteps=80, burnin=20, seed=483022)
    screened = sampler.sample_pruning_chains(model, **controls)
    assert screened.complete
    if case["id"] == "one_free":
        assert screened.chain_diagnostics.observation_bound_rejections.sum() > 0
    monkeypatch.setattr(sampler, "observation_log_bound", lambda *args: (0.0, None))
    baseline = sampler.sample_pruning_chains(model, **controls)
    assert baseline.complete
    for name in (
        "log_gap_draws",
        "threshold_draws",
        "conditional_means",
        "conditional_variances",
        "conditional_probabilities",
    ):
        np.testing.assert_array_equal(getattr(screened, name), getattr(baseline, name))
    np.testing.assert_array_equal(
        screened.chain_diagnostics.final_proposal_scale,
        baseline.chain_diagnostics.final_proposal_scale,
    )
    assert (
        screened.chain_diagnostics.integration_calls.sum()
        <= baseline.chain_diagnostics.integration_calls.sum()
    )


def test_failed_integral_retains_replay_data_and_attempts(monkeypatch):
    """A real proposal failure retains enough information to rerun only that point."""
    model, _ = make_model(cases("one")[0])
    original = sampler._evaluate
    calls = 0

    def limited(model, logs, controls):
        nonlocal calls
        calls += 1
        if calls == 4:
            controls = dict(controls, max_points=4)
        return original(model, logs, controls)

    monkeypatch.setattr(sampler, "_evaluate", limited)
    fit = sampler.sample_pruning_chains(
        model, nchains=2, nsteps=40, burnin=20, seed=483022
    )
    assert not fit.complete and fit.ancestral.empty
    record = fit.chain_diagnostics.iloc[0]
    failure = copy.deepcopy(record.failure)
    assert failure["stage"] == "proposal"
    assert failure["proposed_log_gaps"] and failure["current_log_gaps"]
    assert np.isfinite(failure["current_log_target"]) and 0 <= failure["uniform"] < 1
    assert failure["integration"]["evaluations"]
    assert record.failed_inner_evaluations > 0
    with pytest.raises(sampler.InnerIntegrationError) as caught:
        original(
            model,
            np.array(failure["proposed_log_gaps"]),
            failure["integration"]["controls"],
        )
    assert caught.value.integration["reason"] == failure["integration"]["reason"]


def test_initialization_failure_has_no_fabricated_acceptance_comparison():
    """An initial-state stop has no preceding state or Metropolis uniform."""
    model, _ = make_model(cases("one")[0])
    fit = sampler.sample_pruning_chains(
        model,
        nchains=2,
        nsteps=40,
        burnin=20,
        seed=483022,
        quadrature={"max_points": 4},
    )
    for failure in fit.chain_diagnostics.failure:
        assert failure["stage"] == "initialization"
        assert failure["current_log_gaps"] is None and failure["log_uniform"] is None
        assert failure["proposed_log_gaps"] and failure["integration"]["evaluations"]


def test_failure_audit_scores_saved_proposals_without_refitting(tmp_path, monkeypatch):
    """A saved acceptance comparison is sufficient; missing fits stay visible."""
    from validation.pcm_inference import threshold_rejection_audit as audit
    from validation.pcm_inference.run_validation import write_json

    case = dict(cases("one")[0], log_gap_sd=2.0)
    task = dict(
        id="saved", case=case, identity="recorded", path=str(tmp_path / "fit.json")
    )
    failure = dict(
        stage="proposal",
        proposed_log_gaps=[np.log(20.0)],
        current_log_gaps=[-0.5],
        current_log_target=-20.0,
        uniform=0.5,
        log_uniform=np.log(0.5),
        bound_slack=1e-6,
    )
    write_json(
        tmp_path / "fit.json",
        dict(
            identity="recorded",
            complete=False,
            seconds=0.1,
            error=None,
            chain_diagnostics=[dict(chain=0, failure=failure)],
        ),
    )
    missing = dict(task, id="missing", path=str(tmp_path / "missing.json"))
    manifest, output = tmp_path / "manifest.json", tmp_path / "report.json"
    write_json(
        manifest,
        dict(purpose="test", provenance=audit.audit_source(), tasks=[task, missing]),
    )

    def forbidden(*args, **kwargs):
        raise AssertionError("Score-only audit must not run a fit or an integral")

    monkeypatch.setattr(audit, "evaluate_task", forbidden)
    monkeypatch.setattr(audit, "unit_bound_task", forbidden)
    monkeypatch.setattr(sampler, "adaptive_prune_threshold", forbidden)
    report = audit.score(manifest, output)
    assert report["summary"]["fits"] == 2 and report["summary"]["missing"] == 1
    row = report["failures"][0]
    assert not row["unit_would_reject"] and row["observation_would_reject"]
    assert row["rejection_margin"] > 1
    audit.score(manifest, tmp_path / "again.json")
    assert output.read_bytes() == (tmp_path / "again.json").read_bytes()
