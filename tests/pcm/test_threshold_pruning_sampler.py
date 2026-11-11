"""Contracts and failure semantics for private marginalized-gap sampling."""

import copy

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold import (
    _threshold_pruning_sampler as sampler,
)
from validation.pcm_inference.threshold_pruning_posterior_reference import integrate

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def model(k=3, data=None, **kwargs):
    """Construct a small model without modifying its inputs during sampling."""
    return ThresholdTreeModel(
        toytree.tree("(a:.6,b:1.1,c:1.8);"),
        pd.Series([0, 1, k - 1] if data is None else data),
        k,
        priors=dict(root_sd=1.0, log_gap_mean=-0.5, log_gap_sd=0.5),
        **kwargs,
    )


def run(m, **kwargs):
    """Run a deliberately short contract check."""
    return sampler.sample_pruning_chains(m, nchains=2, nsteps=40, burnin=20, **kwargs)


def test_seed_contract_and_input_immutability():
    """Check repeatability, advancing generators, and an unchanged input model."""
    m = model()
    before = copy.deepcopy(m.__dict__)
    a, b = run(m, seed=15), run(m, seed=np.random.SeedSequence(15))
    assert a.complete and b.complete
    np.testing.assert_array_equal(a.log_gap_draws, b.log_gap_draws)
    assert a.chain_seeds != (a.chain_seeds[0],) * 2
    assert m.free_thresholds and m.fixed_thresholds is None
    assert m.fingerprint == before["fingerprint"]
    assert not a.converged  # A short smoke test is not a validated posterior.
    assert "converged=False" in repr(a)
    assert np.all(np.diff(a.threshold_draws, axis=-1) > 0)
    rng = np.random.default_rng(15)
    c, d = run(m, seed=rng), run(m, seed=rng)
    np.testing.assert_array_equal(c.log_gap_draws, a.log_gap_draws)
    assert c.chain_seeds != d.chain_seeds


def test_multigap_arrays_and_total_variance():
    """Keep conditional moments distinct and include both sources of variance."""
    fit = run(model(4), seed=73)
    assert fit.complete
    assert fit.log_gap_draws.shape == (2, 20, 2)
    np.testing.assert_allclose(
        fit.conditional_probabilities.sum(axis=-1), 1.0, atol=1e-12
    )
    row = fit.ancestral.iloc[0]
    expected = fit.conditional_variances.mean() + fit.conditional_means.var()
    assert row["sd"] ** 2 == pytest.approx(expected, abs=1e-12)
    assert row.between_threshold_variance > 0
    np.testing.assert_allclose(
        row.probabilities, fit.conditional_probabilities.mean(axis=(0, 1))[0]
    )


def test_numerical_failure_stops_instead_of_rejecting(monkeypatch):
    """Preserve an incomplete prefix after an unresolved integral."""
    original = sampler._evaluate
    calls = 0

    def fail_after_prefix(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 25:
            raise ToytreeError("deliberate unresolved integral")
        return original(*args, **kwargs)

    monkeypatch.setattr(sampler, "_evaluate", fail_after_prefix)
    fit = run(model(), seed=13)
    assert not fit.complete and not fit.converged
    assert fit.chain_diagnostics.iloc[0].retained > 0
    assert "unresolved integral" in fit.chain_diagnostics.iloc[0].error
    assert fit.log_gap_draws[0, -1:].shape == (1, 1)
    assert np.isnan(fit.log_gap_draws[0, -1:]).all()
    assert fit.ancestral.empty and (fit.summary.status == "incomplete").all()


def test_actual_inner_budget_failure_is_not_an_ordinary_rejection():
    """Exercise a real quadrature exhaustion before any Metropolis decision."""
    fit = run(model(), seed=2, quadrature=dict(max_points=4))
    assert not fit.complete
    assert fit.chain_diagnostics.error.str.contains("max_points").all()
    assert (fit.chain_diagnostics.proposals == 0).all()
    assert np.isnan(fit.log_gap_draws).all()


def test_fixed_observed_root_support_is_an_exact_zero():
    """Reject incompatible fixed-root categories as exact zero probability."""
    m = ThresholdTreeModel(
        toytree.tree("(a:0,b:1,c:1.5);"),
        pd.Series([1, 0, 2]),
        3,
        root_state=0.5,
        priors=dict(log_gap_mean=-0.5, log_gap_sd=0.5),
    )
    assert sampler._evaluate(m, np.array([np.log(0.2)]), {}) is None
    fit = run(m, seed=6)
    assert fit.complete
    assert (fit.threshold_draws[:, :, 1] > 0.5).all()
    assert fit.chain_diagnostics.support_rejections.sum() > 0
    assert fit.ancestral.iloc[0].probabilities == (0.0, 1.0, 0.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(proposal_scale=0),
        dict(max_draw_memory_mb=0.0001),
        dict(max_seconds=-1),
        dict(quadrature={"unknown": 1}),
        dict(quadrature={"max_seconds": "invalid"}),
        dict(quadrature={"max_order": 4}),
    ],
)
def test_invalid_or_excessive_requests_fail_before_sampling(kwargs):
    """Reject invalid controls and oversized retained arrays."""
    with pytest.raises(ToytreeError):
        run(model(), seed=1, **kwargs)


def test_time_budget_preserves_incomplete_status():
    """Mark a deadline stop incomplete rather than converged."""
    fit = run(model(), seed=5, max_seconds=1e-12)
    assert not fit.complete and not fit.converged
    assert fit.chain_diagnostics.error.str.contains("max_seconds").all()


def test_independent_multigap_reference_recovers_prior():
    """Recover analytic Normal and lognormal moments without trait information."""
    case = dict(
        nstates=4,
        root_mean=0.2,
        root_sd=1.1,
        stem=0.3,
        root_fixed=None,
        log_gap_mean=-0.5,
        log_gap_sd=0.5,
        times=[0.6, 1.1],
        states=[-1, -1],
    )
    target = integrate(case, order=64, root_order=64, tail_sd=9)
    assert target["evidence"] == pytest.approx(1.0, abs=1e-12)
    assert target["means"]["ancestor"] == pytest.approx(0.2, abs=1e-10)
    assert target["seconds"]["ancestor"] == pytest.approx(
        0.2**2 + 1.1**2 + 0.3, abs=1e-10
    )
    for i in range(2):
        assert target["means"][f"log_gap[{i}]"] == pytest.approx(-0.5, abs=1e-12)
        assert target["seconds"][f"log_gap[{i}]"] == pytest.approx(0.5, abs=1e-12)
    assert target["means"]["threshold[2]"] == pytest.approx(
        2 * np.exp(-0.5 + 0.5**2 / 2), abs=1e-10
    )


def test_marginal_target_has_the_log_gap_prior_without_a_jacobian():
    """An unobserved tree gives likelihood one and the declared log-gap density."""
    m = model(data=[None, None, None])
    for logs in (np.array([-0.7]), np.array([0.4])):
        point = sampler._evaluate(m, logs, {})
        expected = (
            -0.5 * np.log(2 * np.pi) - np.log(0.5) - 0.5 * ((logs[0] + 0.5) / 0.5) ** 2
        )
        assert point["log_likelihood"] == pytest.approx(0.0, abs=1e-10)
        assert point["log_target"] == pytest.approx(expected, abs=1e-10)


def test_enormous_draw_request_is_rejected_before_step_allocation():
    """Bound the schedule as well as the larger retained arrays."""
    with pytest.raises(ToytreeError, match="max_draw_memory_mb"):
        sampler.sample_pruning_chains(model(), nsteps=10**12, burnin=0)


def test_thinning_changes_storage_without_changing_the_chain():
    """Retained steps select the same trajectory under independent storage strides."""
    m = model()
    full = sampler.sample_pruning_chains(
        m, nchains=2, nsteps=80, burnin=20, thin=1, seed=29
    )
    sparse = sampler.sample_pruning_chains(
        m, nchains=2, nsteps=80, burnin=20, thin=3, seed=29
    )
    assert full.complete and sparse.complete
    np.testing.assert_array_equal(sparse.sample_steps, full.sample_steps[::3])
    np.testing.assert_array_equal(sparse.log_gap_draws, full.log_gap_draws[:, ::3])
    np.testing.assert_array_equal(
        sparse.conditional_probabilities, full.conditional_probabilities[:, ::3]
    )
