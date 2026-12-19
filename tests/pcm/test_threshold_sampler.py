"""Conditional sampling in extreme tails and exact special-case posterior draws."""

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.stats import truncnorm

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_sampler import TruncatedNormal, sample_chains
from toytree.utils import ToytreeError


@pytest.mark.parametrize(
    "a,b",
    [
        (-np.inf, np.inf),
        (-np.inf, -2.0),
        (2.0, np.inf),
        (-0.5, 0.7),
        (-3.0, 0.4),
        (0.0, 3.0),
        (4.0, 4.01),
        (-4.01, -4.0),
    ],
)
def test_conditional_quantiles_match_independent_distribution(a, b):
    """Empirical quantiles use independent scipy CDF values with MC tolerances."""
    size = 30000
    sampler = TruncatedNormal(np.random.default_rng(451))
    values = sampler.sample(np.zeros(size), 1.0, a, b)
    assert np.all((values >= a) & (values < b))
    for probability in [0.1, 0.5, 0.9]:
        point = truncnorm.ppf(probability, a, b)
        actual = np.mean(values <= point)
        assert abs(actual - probability) < 6 * np.sqrt(
            probability * (1 - probability) / size
        )


@pytest.mark.parametrize("a", [10.0, 40.0, 100.0, 1e20])
def test_far_tail_excess_is_not_lost_to_mean_cancellation(a):
    """Boundary-anchored sampling retains excesses even when a+excess rounds to a."""
    count = 40000
    sampler = TruncatedNormal(np.random.default_rng(881))
    values = sampler.sample(np.full(count, -a), 1.0, 0.0, np.inf)
    # Independently integrate scaled excess u=a*x, avoiding huge normalizing constants.
    mass = quad(lambda u: np.exp(-u - 0.5 * (u / a) ** 2), 0, np.inf, epsabs=1e-12)[0]
    mean = (
        quad(lambda u: u * np.exp(-u - 0.5 * (u / a) ** 2), 0, np.inf, epsabs=1e-12)[0]
        / mass
    )
    second = (
        quad(
            lambda u: u * u * np.exp(-u - 0.5 * (u / a) ** 2), 0, np.inf, epsabs=1e-12
        )[0]
        / mass
    )
    assert np.all(values > 0)
    assert abs(np.mean(a * values) - mean) < 6 * np.sqrt((second - mean**2) / count)
    reflected = TruncatedNormal(np.random.default_rng(881)).sample(
        np.full(count, a), 1.0, -np.inf, 0.0
    )
    np.testing.assert_array_equal(reflected, -values)


def test_narrow_central_interval_does_not_subtract_equal_cdfs():
    """A tiny finite interval is uniform to working precision, not a point mass."""
    sampler = TruncatedNormal(np.random.default_rng(811))
    values = sampler.sample(np.zeros(20000), 1.0, 0.0, 1e-100) / 1e-100
    assert np.all((values >= 0) & (values < 1))
    assert abs(values.mean() - 0.5) < 6 * np.sqrt(1 / 12 / len(values))
    assert len(np.unique(values)) == len(values)


@pytest.mark.parametrize("bounds", [(0.0, 0.0), (1.0, 0.0), (np.nan, 1.0)])
def test_impossible_intervals_are_rejected(bounds):
    """A zero-width or invalid event cannot become a finite clipped draw."""
    with pytest.raises(ToytreeError):
        TruncatedNormal(np.random.default_rng(1)).sample(0.0, 1.0, *bounds)


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_zero_edge_root_posterior_is_exact_independent_half_normal(sampler):
    """The contracted one-liability model is sampled independently every sweep."""
    tree = toytree.tree("(a:0,b:0);")
    model = ThresholdTreeModel(tree, pd.Series([1, 1], index=["a", "b"]), 2)
    result = sample_chains(model, sampler=sampler, nsteps=1500, burnin=100, seed=25)
    assert all(r["error"] is None for r in result["chain_diagnostics"])
    x = result["group_liability_draws"].ravel()
    mean = 2 * np.sqrt(2 / np.pi)
    variance = 4 * (1 - 2 / np.pi)
    assert abs(x.mean() - mean) < 6 * np.sqrt(variance / len(x))
    assert np.all(x >= 0)
    assert np.all(result["threshold_draws"] == 0)


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_fixed_root_gap_posterior_is_exact_truncated_log_normal(sampler):
    """With root=1 in category 2, the sole log gap is a Normal truncated at zero."""
    tree = toytree.tree("(a:0,b:0);")
    model = ThresholdTreeModel(tree, pd.Series([2], index=["a"]), 3, root_state=1.0)
    result = sample_chains(model, sampler=sampler, nsteps=1500, burnin=100, seed=28)
    assert all(r["error"] is None for r in result["chain_diagnostics"])
    logs = np.log(result["threshold_draws"][:, :, 1]).ravel()
    assert np.all(logs < 0)
    assert abs(logs.mean() + np.sqrt(2 / np.pi)) < 6 * np.sqrt(
        (1 - 2 / np.pi) / len(logs)
    )
    np.testing.assert_array_equal(result["group_liability_draws"], 1.0)


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_missing_categories_do_not_constrain_free_gaps(sampler):
    """With no observations, log-gap draws retain their declared proper prior."""
    tree = toytree.tree("(a:.3,b:.7);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float, name="X"), 3)
    result = sample_chains(model, sampler=sampler, nsteps=1000, burnin=100, seed=44)
    assert all(r["error"] is None for r in result["chain_diagnostics"])
    logs = np.log(result["threshold_draws"][:, :, 1]).ravel()
    assert abs(logs.mean()) < 6 / np.sqrt(len(logs))
    assert abs(logs.var() - 1) < 6 * np.sqrt(2 / len(logs))


def test_complete_sampler_preserves_internal_and_missing_evidence():
    """All moves preserve ordered intervals, fixed roots and exact-zero identities."""
    tree = toytree.tree("((a:0,b:.3):.7,c:1);")
    data = pd.Series([1, 2, 0], index=["a", "c", tree.treenode.idx], name="X")
    model = ThresholdTreeModel(tree, data, 3, root_state=-0.2)
    result = sample_chains(model, nsteps=150, burnin=50, nchains=2, seed=3)
    assert all(r["error"] is None for r in result["chain_diagnostics"])
    for chain in range(2):
        for values, cuts in zip(
            result["group_liability_draws"][chain], result["threshold_draws"][chain]
        ):
            lo, hi = model.intervals(cuts)
            assert np.all((values >= lo) & (values < hi))
            assert values[model.root] == -0.2
    repeated = sample_chains(model, nsteps=150, burnin=50, nchains=2, seed=3)
    np.testing.assert_array_equal(
        result["group_liability_draws"], repeated["group_liability_draws"]
    )
    np.testing.assert_array_equal(
        result["threshold_draws"], repeated["threshold_draws"]
    )


def test_numerical_chain_failure_retains_completed_draws_and_other_chains(monkeypatch):
    """A failure retains its partial trace and cannot signal successful sampling."""
    from toytree.pcm.src.threshold import _threshold_sampler as module

    tree = toytree.tree("(a:.3,b:.7);")
    model = ThresholdTreeModel(tree, pd.Series([0, 1], index=["a", "b"]), 2)
    original = module._sweep
    count = 0

    def failing(*args):
        nonlocal count
        count += 1
        if count == 31:
            raise ToytreeError("controlled numerical failure")
        return original(*args)

    monkeypatch.setattr(module, "_sweep", failing)
    result = sample_chains(model, nsteps=60, burnin=20, nchains=2, seed=5)
    assert result["chain_diagnostics"][0]["retained_draws"] == 10
    assert "controlled numerical failure" in result["chain_diagnostics"][0]["error"]
    assert np.isfinite(result["group_liability_draws"][0, :10]).all()
    assert np.isnan(result["group_liability_draws"][0, 10:]).all()
    assert result["chain_diagnostics"][1]["error"] is None
    assert result["chain_diagnostics"][1]["retained_draws"] == 40


@pytest.mark.parametrize(
    "kwargs",
    [
        {"nchains": 1},
        {"nsteps": True},
        {"burnin": -1},
        {"burnin": 100},
        {"thin": 100},
        {"thin": False},
        {"seed": True},
    ],
)
def test_invalid_sampling_controls_are_explicit(kwargs):
    """Reject invalid controls before running a chain or reporting diagnostics."""
    tree = toytree.tree("(a:1,b:1);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float), 2)
    controls = dict(nsteps=100, burnin=20, nchains=2)
    controls.update(kwargs)
    with pytest.raises(ToytreeError):
        sample_chains(model, **controls)
