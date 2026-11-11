"""Estimated thresholds agree with independently marginalized tip likelihoods."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src._shared._mcmc_diagnostics import chain_diagnostics
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _fit
from validation.pcm_inference.research.threshold.fit import _fit as research_fit
from validation.pcm_inference.threshold_multigap_reference import star_multigap_moments

FIXTURES = json.loads(
    (
        Path(__file__).parents[2]
        / "validation/pcm_inference/fixtures/threshold_multigap_quadrature.json"
    ).read_text()
)


def test_independent_quadrature_recovers_multigap_prior_moments():
    """With no tip evidence, Gaussian and cumulative lognormal moments are analytic."""
    result = star_multigap_moments([0.6, 1.1], [-1, -1], 5, order=16)
    assert result["evidence"] == pytest.approx(1.0, abs=1e-12)
    assert result["means"]["root_liability"] == pytest.approx(0.0, abs=1e-12)
    assert result["variances"]["root_liability"] == pytest.approx(1.0, abs=1e-12)
    for i in range(3):
        assert result["means"][f"log_gap[{i}]"] == pytest.approx(-0.5, abs=1e-12)
        assert result["variances"][f"log_gap[{i}]"] == pytest.approx(0.25, abs=1e-12)
        assert result["means"][f"threshold[{i+1}]"] == pytest.approx(
            (i + 1) * np.exp(-0.5 + 0.25 / 2), abs=1e-12
        )


@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda f: f["case"]["name"])
def test_stored_multigap_targets_stabilize_with_integration_order(fixture):
    """Higher integration orders reproduce posterior moments beyond MCMC precision."""
    low, high = fixture["calculations"][-2:]
    np.testing.assert_allclose(
        list(low["means"].values()), list(high["means"].values()), rtol=0, atol=2e-8
    )
    np.testing.assert_allclose(
        list(low["variances"].values()),
        list(high["variances"].values()),
        rtol=0,
        atol=2e-8,
    )
    args = {k: v for k, v in fixture["case"].items() if k != "name"}
    replay = star_multigap_moments(**args, order=32)
    np.testing.assert_allclose(
        list(replay["means"].values()), list(high["means"].values()), rtol=0, atol=1e-6
    )


@pytest.mark.parametrize(
    "schedule",
    [
        (),
        pytest.param(("scale",), marks=pytest.mark.threshold_research),
        pytest.param(("shift",), marks=pytest.mark.threshold_research),
        ("scale", "shift"),
        pytest.param("collapsed", marks=pytest.mark.threshold_research),
    ],
    ids=["gibbs", "scale", "shift", "both", "collapsed"],
)
@pytest.mark.parametrize("fixture", FIXTURES, ids=lambda f: f["case"]["name"])
def test_multigap_posterior_matches_quadrature(fixture, schedule):
    """Multiple gaps, fixed/free roots and missing tips use an external target."""
    case = fixture["case"]
    k = case["nstates"]
    tree = toytree.tree(
        "(" + ",".join(f"t{i}:{d}" for i, d in enumerate(case["durations"])) + ");"
    )
    data = pd.Series([None if s < 0 else s for s in case["states"]])
    model = ThresholdTreeModel(
        tree,
        data,
        k,
        root_state=case.get("root_fixed"),
        priors=dict(root_sd=1.0, log_gap_mean=-0.5, log_gap_sd=0.5),
    )
    fitter = _fit
    if schedule == "collapsed":
        model._collapsed_terminal = True
        fitter = research_fit
    elif schedule in (("scale",), ("shift",)):
        model._joint_move_schedule = schedule
        fitter = research_fit
    fit = fitter(
        model,
        nchains=4,
        nsteps=6000,
        burnin=1000,
        thin=2,
        seed=3107,
        sampler="blocked" if schedule and schedule != "collapsed" else "gibbs",
    )
    assert fit.complete
    expected = fixture["calculations"][-1]
    quantities = {"root_liability": fit.root_draws}
    for i in range(k - 2):
        quantities[f"log_gap[{i}]"] = np.log(
            fit.threshold_draws[:, :, i + 1] - fit.threshold_draws[:, :, i]
        )
        quantities[f"threshold[{i + 1}]"] = fit.threshold_draws[:, :, i + 1]
    for name, target in expected["means"].items():
        row = fit.parameter_summary.loc[name]
        if row.fixed:
            assert row["mean"] == pytest.approx(target, abs=1e-12)
        else:
            assert row.rhat < 1.04
            assert row.ess_mean > 200
            assert abs(row["mean"] - target) < 6 * row.mcse_mean + 2e-8
            # Correct means alone cannot detect a sampler with incorrect spread.
            # Squared draws estimate E[X^2]; their own autocorrelation determines
            # Monte Carlo uncertainty, rather than treating draws as independent.
            squares = quantities[name] ** 2
            second = chain_diagnostics(squares)
            target_second = expected["variances"][name] + target**2
            assert second["rhat"] < 1.04
            assert second["ess_mean"] > 200
            assert abs(squares.mean() - target_second) < (
                6 * second["mcse_mean"] + 2e-8
            )
