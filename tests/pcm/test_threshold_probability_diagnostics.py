"""Probability-mean gates distinguish quantile ties from inadequate sampling."""

import numpy as np
import pytest

from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import (
    _summarize_block,
    _summarize_probability_block,
)


def summarize(values):
    """Summarize."""
    return _summarize_probability_block(values[..., None], [False])[0]


@pytest.mark.parametrize("p", [0.01, 0.5, 0.99])
def test_binary_mean_can_pass_with_undefined_quantile_ess(p):
    """Binary mean can pass with undefined quantile ess."""
    values = (np.random.default_rng(281).uniform(size=(4, 10000)) < p).astype(float)
    row = summarize(values)
    assert row["status"] == "passed"
    if p >= 0.5:
        assert np.isnan(row["ess_tail"])
    assert abs(row["mean"] - p) < 5 * row["mcse_mean"]
    # Parameter/interval reporting retains the established rule.
    if p >= 0.5:
        assert (
            _summarize_block(values[..., None], [False], True)[0]["status"] != "passed"
        )


def test_balanced_binary_draws_use_informative_rank_rhat():
    """Balanced binary draws use informative rank rhat."""
    rng = np.random.default_rng(281)
    values = np.stack([rng.permutation(np.tile([0.0, 1.0], 5000)) for _ in range(4)])
    row = summarize(values)
    assert row["status"] == "passed"
    assert np.isfinite(row["rhat"])


def test_smooth_near_certain_probability_keeps_mean_precision():
    """Smooth near certain probability keeps mean precision."""
    rng = np.random.default_rng(281)
    values = 1 - rng.exponential(0.01, (4, 10000))
    values[values > 0.995] = 1
    row = summarize(values)
    assert np.isnan(row["ess_tail"])
    assert row["status"] == "passed"
    # A tiny smooth expectation is not an unvisited Bernoulli outcome.
    tiny = rng.uniform(0, 2e-12, (4, 10000))
    assert summarize(tiny)["status"] == "passed"


@pytest.mark.parametrize("kind", ["constant", "chain_stuck", "disagree", "rare"])
def test_inadequate_probability_sequences_remain_flagged(kind):
    """Inadequate probability sequences remain flagged."""
    rng = np.random.default_rng(281)
    values = rng.uniform(size=(4, 10000))
    if kind == "constant":
        values[:] = 0
    elif kind == "chain_stuck":
        values[0] = 0.5
    elif kind == "disagree":
        values = values * 0.01 + np.arange(4)[:, None] / 4
    else:
        values[:] = 0
        for chain in range(4):
            values[chain, rng.choice(10000, 3, replace=False)] = 1
    row = summarize(values)
    assert row["status"] != "passed"
    if kind == "constant":
        assert row["status"] == "unvisited_or_unmoving"
        assert np.isnan(row["mcse_mean"])
    if kind == "rare":
        assert row["status"] == "insufficient_events"


def test_independent_repetitions_calibrate_bernoulli_mcse():
    """Independent repetitions calibrate bernoulli mcse."""
    # True variance p*(1-p)/N is independent of the diagnostic implementation.
    rng = np.random.default_rng(8171)
    for p in [0.01, 0.5, 0.99]:
        rows = [
            summarize((rng.uniform(size=(4, 1500)) < p).astype(float))
            for _ in range(80)
        ]
        estimates = np.array([r["mean"] for r in rows])
        errors = np.array([r["mcse_mean"] for r in rows])
        target_sd = np.sqrt(p * (1 - p) / 6000)
        assert 0.7 < np.std(estimates, ddof=1) / target_sd < 1.3
        assert 0.8 < np.sqrt(np.mean(errors**2)) / target_sd < 1.2
        assert np.count_nonzero(abs(estimates - p) <= 2 * errors) >= 68
