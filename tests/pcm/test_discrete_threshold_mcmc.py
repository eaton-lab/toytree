"""Public threshold fitting/reconstruction contracts and independent integrals."""

import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src._shared._mcmc_diagnostics import chain_diagnostics
from toytree.pcm.src._shared.aic_table import PCMModelResult
from toytree.utils import ToytreeError
from validation.pcm_inference.threshold_references import star_root_moments


@pytest.fixture(scope="module")
def fitted():
    """Use a short, complete fit for interface checks, without claiming mixing."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    data = pd.Series(["low", "high", None], index=["a", "b", "c"], name="size")
    fit = toytree.pcm.fit_discrete_threshold_mcmc(
        tree,
        data,
        3,
        state_labels=["low", "middle", "high"],
        nchains=2,
        nsteps=100,
        burnin=20,
        thin=2,
        seed=17,
    )
    return tree, data, fit


def reconstruct(tree, data, fit, **kwargs):
    """Suppress the expected short-chain warning while checking other contracts."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Threshold chains need further mixing"
        )
        return toytree.pcm.infer_ancestral_states_discrete_threshold(
            tree, data, len(fit.state_labels), model_fit=fit, **kwargs
        )


def test_result_is_posterior_with_complete_diagnostics(fitted):
    """Completion and adequate sampling are separate, with no fabricated AIC."""
    tree, _, fit = fitted
    assert isinstance(fit, toytree.pcm.PCMDiscreteThresholdMCMCFitResult)
    assert not isinstance(fit, PCMModelResult)
    assert not hasattr(fit, "log_likelihood") and not hasattr(fit, "aic")
    assert fit.complete and not fit.converged
    assert fit.liability_draws.shape == (2, 40, tree.nnodes)
    assert fit.threshold_draws.shape == (2, 40, 2)
    assert fit.prior_version == "threshold-bm-v1"
    np.testing.assert_array_equal(fit.sample_steps, np.arange(21, 101, 2))
    assert fit.chain_diagnostics.retained_draws.tolist() == [40, 40]
    assert fit.chain_diagnostics.error.isna().all()
    assert len(set(fit.chain_seeds)) == 2
    assert fit.parameter_summary.index.tolist() == [
        "root_liability",
        "threshold[0]",
        "threshold[1]",
        "log_gap[0]",
    ]
    fixed = fit.summary.loc["threshold[0]"]
    assert fixed.status == "fixed" and fixed.mcse_mean == 0 and np.isnan(fixed.rhat)
    assert fit.liability_summary.shape[0] == tree.nnodes


def test_reconstruction_averages_paired_draws_and_reuses_without_sampling(
    fitted, monkeypatch
):
    """Posterior probabilities include threshold uncertainty, independently counted."""
    import importlib

    module = importlib.import_module(
        "toytree.pcm.src.threshold.fit_discrete_threshold_mcmc"
    )
    monkeypatch.setattr(
        module, "sample_chains", lambda *a, **k: pytest.fail("refitted")
    )
    tree, data, fit = fitted
    result = reconstruct(tree, data.iloc[::-1], fit, probability_method="indicator")
    assert result["model_fit"] is fit
    frame = result["data"]
    draws = fit.liability_draws
    categories = (draws[..., None] >= fit.threshold_draws[:, :, None, :]).sum(axis=-1)
    expected = np.stack([(categories == s).mean(axis=(0, 1)) for s in range(3)], axis=1)
    np.testing.assert_allclose(frame.size_anc_posterior.tolist(), expected)
    np.testing.assert_allclose(frame.size_liability_mean, draws.mean(axis=(0, 1)))
    np.testing.assert_allclose(
        frame.size_liability_lower, np.quantile(draws, 0.025, axis=(0, 1))
    )
    assert frame.loc[0, "size_anc_posterior"] == (1.0, 0.0, 0.0)
    assert frame.loc[1, "size_anc_posterior"] == (0.0, 0.0, 1.0)
    assert frame.loc[0, "size_anc_mcse"] == (0.0, 0.0, 0.0)
    assert frame.loc[0, "size_liability_upper"] > frame.loc[0, "size_liability_lower"]
    assert "size_anc" not in tree.features
    copied = tree.copy()
    reconstruct(copied, data, fit, inplace=True)
    assert "size_anc" in copied.features
    assert "size_anc" not in tree.features


def test_reconstruction_warns_for_complete_poor_mixing(fitted):
    """A short complete run is inspectable, but its reconstruction warns."""
    tree, data, fit = fitted
    with pytest.warns(UserWarning, match="mixing checks"):
        tree.pcm.infer_ancestral_states_discrete_threshold(data, 3, model_fit=fit)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"state_labels": ["high", "middle", "low"]},
        {"thresholds": [0.0, 1.0]},
        {"root_state": 1.0},
        {"priors": {"root_sd": 3.0}},
        {"inplace": 1},
    ],
)
def test_reuse_rejects_configuration_conflicts(fitted, kwargs):
    """Default arguments defer to the fit; conflicting explicit settings do not."""
    tree, data, fit = fitted
    with pytest.raises(ToytreeError):
        reconstruct(tree, data, fit, **kwargs)


def test_reuse_rejects_different_evidence(fitted):
    """Identity, data, length and topology changes cannot reuse old posterior draws."""
    tree, data, fit = fitted
    altered = data.copy()
    altered.loc["a"] = "middle"
    with pytest.raises(ToytreeError, match="differ"):
        reconstruct(tree, altered, fit)
    altered_tree = tree.copy()
    altered_tree[0]._dist *= 2
    with pytest.raises(ToytreeError, match="differ"):
        reconstruct(altered_tree, data, fit)
    with pytest.raises(ToytreeError, match="nstates"):
        toytree.pcm.infer_ancestral_states_discrete_threshold(
            tree, data, 4, model_fit=fit
        )
    with pytest.raises(ToytreeError, match="model_fit must"):
        toytree.pcm.infer_ancestral_states_discrete_threshold(
            tree, data, 3, model_fit=object()
        )


def test_seed_and_aligned_rows_reproduce_all_draws(fitted):
    """Independent streams repeat exactly for integer and SeedSequence seeds."""
    tree, data, fit = fitted
    for seed in [17, np.random.SeedSequence(17)]:
        repeated = tree.pcm.fit_discrete_threshold_mcmc(
            data.iloc[::-1],
            3,
            state_labels=fit.state_labels,
            nchains=2,
            nsteps=100,
            burnin=20,
            thin=2,
            seed=seed,
        )
        np.testing.assert_array_equal(repeated.liability_draws, fit.liability_draws)
        np.testing.assert_array_equal(repeated.threshold_draws, fit.threshold_draws)
    rng = np.random.default_rng(17)
    first = tree.pcm.fit_discrete_threshold_mcmc(
        data, 3, state_labels=fit.state_labels, nchains=2, nsteps=20, burnin=0, seed=rng
    )
    second = tree.pcm.fit_discrete_threshold_mcmc(
        data, 3, state_labels=fit.state_labels, nchains=2, nsteps=20, burnin=0, seed=rng
    )
    assert first.chain_seeds != second.chain_seeds


def test_failed_chain_has_no_pooled_posterior_and_cannot_reconstruct(monkeypatch):
    """Partial traces remain inspectable without silently dropping a failed chain."""
    from toytree.pcm.src.threshold import _threshold_sampler

    tree = toytree.tree("(a:.3,b:.7);")
    data = pd.Series([0, 1], index=["a", "b"])
    original = _threshold_sampler._sweep
    calls = 0

    def fail_once(*args):
        nonlocal calls
        calls += 1
        if calls == 25:
            raise ToytreeError("controlled failure")
        return original(*args)

    monkeypatch.setattr(_threshold_sampler, "_sweep", fail_once)
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data, 2, nchains=2, nsteps=40, burnin=10, seed=4
    )
    assert not fit.complete and not fit.converged
    assert fit.chain_diagnostics.retained_draws.tolist() == [14, 30]
    assert np.isfinite(fit.liability_draws[0, :14]).all()
    assert np.isnan(fit.liability_draws[0, 14:]).all()
    assert fit.summary["mean"].isna().all()
    assert set(fit.summary.status) == {"incomplete"}
    with pytest.raises(ToytreeError, match="incomplete chains"):
        reconstruct(tree, data, fit)


@pytest.mark.parametrize("root", [-1.0, 0.0, 1.0])
def test_fixed_root_and_zero_edges_have_exact_support(root):
    """Fixed quantities have zero MC error, including fixed root-category events."""
    tree = toytree.tree("(a:0,b:0);")
    data = pd.Series(np.nan, index=["a", "b"])
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data, 3, root_state=root, nchains=2, nsteps=50, burnin=0, seed=71
    )
    np.testing.assert_array_equal(fit.liability_draws, np.full((2, 50, 3), root))
    assert fit.summary.loc["root_liability", "status"] == "fixed"
    result = reconstruct(tree, data, fit)
    diagnostics = result["probability_diagnostics"]
    assert diagnostics.loc[(tree.treenode.idx, 0), "status"] == "fixed"
    if root <= 0:
        assert (diagnostics.status == "fixed").all()


@pytest.mark.parametrize(
    "states,cuts,prior",
    [
        ([0, 1, 1], [0.0], {"root_mean": 0.3, "root_sd": 1.2}),
        ([0, 1, 2], [0.0, 0.8], {"root_mean": -0.2, "root_sd": 2.0}),
        ([1, -1, 1], [0.0], {"root_mean": 0.0, "root_sd": 2.0}),
    ],
)
def test_posterior_root_matches_independent_quadrature(states, cuts, prior):
    """Posterior moments/probabilities agree within measured Monte Carlo error."""
    durations = [0.2, 0.7, 1.4]
    tree = toytree.tree("(a:.2,b:.7,c:1.4);")
    data = pd.Series(
        [s if s >= 0 else np.nan for s in states], index=["a", "b", "c"], name="X"
    )
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        len(cuts) + 1,
        thresholds=cuts,
        priors=prior,
        nchains=4,
        nsteps=4000,
        burnin=1000,
        seed=384,
    )
    assert fit.complete
    root_summary = fit.summary.loc["root_liability"]
    assert root_summary.rhat < 1.03 and root_summary.ess_mean > 400
    reference = star_root_moments(durations, states, cuts, **prior)
    assert abs(root_summary["mean"] - reference["mean"]) < 6 * root_summary.mcse_mean
    squared = (fit.root_draws - reference["mean"]) ** 2
    variance_mcse = chain_diagnostics(squared)["mcse_mean"]
    assert abs(squared.mean() - reference["variance"]) < 6 * variance_mcse
    edges = [-np.inf, *cuts, np.inf]
    for state in range(len(cuts) + 1):
        numerator = star_root_moments(
            durations, states, cuts, **prior, root_interval=edges[state : state + 2]
        )
        expected = numerator["probability"] / reference["probability"]
        indicator = (
            (fit.root_draws >= edges[state]) & (fit.root_draws < edges[state + 1])
        ).astype(float)
        mcse = chain_diagnostics(indicator)["mcse_mean"]
        assert np.isfinite(mcse) and abs(indicator.mean() - expected) < 6 * mcse


def test_free_gap_posterior_matches_independent_integral():
    """Nontrivial interval data reweight the prior; Gibbs draws follow that density."""
    from validation.pcm_inference.threshold_references import fixed_root_gap_moments

    tree = toytree.tree("(a:.2,b:.7,c:1.4);")
    states = [0, 1, 2]
    data = pd.Series(states, index=["a", "b", "c"])
    priors = {"log_gap_mean": -0.2, "log_gap_sd": 0.8}
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        3,
        root_state=0.3,
        priors=priors,
        nchains=4,
        nsteps=6000,
        burnin=1000,
        seed=965,
    )
    reference = fixed_root_gap_moments([0.2, 0.7, 1.4], states, root=0.3, **priors)
    assert fit.complete
    for quantity, key in [("log_gap[0]", "log_gap_mean"), ("threshold[1]", "gap_mean")]:
        row = fit.summary.loc[quantity]
        assert row.rhat < 1.03 and row.ess_mean > 400
        assert abs(row["mean"] - reference[key]) < 6 * row.mcse_mean
    squared = (fit.threshold_draws[:, :, 1] - reference["gap_mean"]) ** 2
    assert abs(squared.mean() - reference["gap_variance"]) < (
        6 * chain_diagnostics(squared)["mcse_mean"]
    )
    np.testing.assert_array_equal(fit.root_draws, np.full((4, 5000), 0.3))
