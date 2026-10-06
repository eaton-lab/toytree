"""Posterior means, spreads and cross moments versus independent integrals."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.traits._threshold_diagnostics import chain_diagnostics
from validation.pcm_inference.threshold_ou_reference import (
    REFERENCE_CASES,
    integrate_case,
)


@pytest.mark.parametrize("name", list(REFERENCE_CASES))
@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_ou_posterior_against_small_star_integrals(name, sampler):
    """Check ou posterior against small star integrals."""
    config = REFERENCE_CASES[name]
    tree = toytree.tree(
        "(" + ",".join(f"t{i}:{t}" for i, t in enumerate(config["times"])) + ")root;"
    )
    data = pd.Series(config["states"], index=range(tree.ntips))
    if "root_state" in config:
        data.loc[tree.nnodes - 1] = config["root_state"]
    settings = dict(
        model="OU",
        alpha=config["alpha"],
        optimum=config["optima"][0],
        thresholds=config["cuts"],
    )
    if config["root_model"] == "fixed":
        settings["root_state"] = config["root"]
    free = config["free"]
    priors = {}
    if "log_alpha" in free:
        settings["alpha"] = None
        priors.update(zip(["log_alpha_mean", "log_alpha_sd"], free["log_alpha"]))
    if "log_gap[0]" in free:
        settings["thresholds"] = None
        priors.update(zip(["log_gap_mean", "log_gap_sd"], free["log_gap[0]"]))
    if "root" in free:
        settings["root_model"] = "prior"
        priors.update(zip(["root_mean", "root_sd"], free["root"]))
    if "codes" in config:
        settings["regime"] = pd.Series(config["codes"] + [0])
        settings["optimum"] = {
            i: None if f"optimum[{i}]" in free else value
            for i, value in enumerate(config["optima"])
        }
        priors["optimum_mean"] = {
            i: free.get(f"optimum[{i}]", (0.0, 1.0))[0]
            for i in range(len(config["optima"]))
        }
        priors["optimum_sd"] = {
            i: free.get(f"optimum[{i}]", (0.0, 1.0))[1]
            for i in range(len(config["optima"]))
        }
    elif "optimum[0]" in free:
        settings["optimum"] = None
        priors.update(zip(["optimum_mean", "optimum_sd"], free["optimum[0]"]))
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        3,
        priors=priors,
        sampler=sampler,
        nchains=4,
        nsteps=7000,
        burnin=1500,
        seed=7713,
        **settings,
    )
    assert fit.complete, fit.chain_diagnostics
    target = integrate_case(name)
    assert (
        target["estimated_integrated_error_bound"]
        + target["prior_moment_tail_error_bound"]
    ) < 2e-7
    samples = {
        "root": fit.root_draws,
        "alpha": fit.alpha_draws,
        "log_alpha": np.log(fit.alpha_draws),
    }
    for i in range(len(config["optima"])):
        samples[f"optimum[{i}]"] = fit.optimum_draws[:, :, i]
    if "log_gap[0]" in free:
        samples.update(
            {
                "log_gap[0]": np.log(fit.threshold_draws[:, :, 1]),
                "threshold[1]": fit.threshold_draws[:, :, 1],
            }
        )
    samples.update({f"{k}**2": v * v for k, v in list(samples.items())})
    samples["root*optimum[-1]"] = fit.root_draws * fit.optimum_draws[:, :, -1]
    categories = (fit.root_draws[:, :, None] >= fit.threshold_draws).sum(-1)
    for i in range(3):
        samples[f"root_probability[{i}]"] = (categories == i).astype(float)
    for quantity, draws in samples.items():
        expected = target["moments"][quantity]
        if np.ptp(draws) == 0:
            assert draws.flat[0] == pytest.approx(expected, abs=2e-7)
            continue
        diagnostics = chain_diagnostics(draws)
        assert diagnostics["ess_mean"] > 100, (name, quantity, diagnostics)
        allowance = 6 * diagnostics["mcse_mean"] + 2e-7
        assert abs(draws.mean() - expected) < allowance, (
            name,
            quantity,
            draws.mean(),
            expected,
            allowance,
        )


@pytest.mark.parametrize("root_model", ["prior", "optimum"])
@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_joint_gaussian_conditioning_with_one_observed_tip(root_model, sampler):
    """Integrate Normal optima/root analytically before conditioning on a category."""
    from scipy.stats import norm

    tree = toytree.tree("((a:.3,b:.5)i:.7,c:.9)r;")
    regimes = pd.Series([1, 1, 0, 0, 0])
    alpha = 0.8
    prior_means = np.array([0.2, -0.3])
    prior_sds = np.array([0.7, 0.9])
    # Independent source variables: two optima, a prior root, and one innovation
    # per nonroot node. This propagation does not use the production model.
    nsource = 3 + tree.nnodes - 1
    coefficients = np.zeros((tree.nnodes, nsource))
    means = np.zeros(tree.nnodes)
    variances = np.r_[prior_sds**2, 1.2**2, np.zeros(tree.nnodes - 1)]
    if root_model == "optimum":
        means[-1] = prior_means[0]
        coefficients[-1, 0] = 1
    else:
        means[-1] = 0.1
        coefficients[-1, 2] = 1
    for node in tree.traverse("preorder"):
        if node.up is None:
            continue
        a = np.exp(-alpha * node.dist)
        r = regimes[node.idx]
        means[node.idx] = a * means[node.up.idx] + (1 - a) * prior_means[r]
        coefficients[node.idx] = a * coefficients[node.up.idx]
        coefficients[node.idx, r] += 1 - a
        coefficients[node.idx, 3 + node.idx] = 1
        variances[3 + node.idx] = (1 - np.exp(-2 * alpha * node.dist)) / (2 * alpha)
    design = np.vstack([coefficients, np.eye(nsource)[:2]])
    mu = np.r_[means, prior_means]
    covariance = (design * variances) @ design.T
    # Observe only that a's liability is positive. Standard truncated Normal
    # moments then give every posterior first, second, and cross moment.
    observed = 0
    sd = np.sqrt(covariance[observed, observed])
    lower = -mu[observed] / sd
    ratio = norm.pdf(lower) / norm.sf(lower)
    ez = ratio
    vz = 1 + lower * ratio - ratio**2
    expected_mean = mu + covariance[:, observed] / sd * ez
    expected_cov = covariance + np.outer(
        covariance[:, observed], covariance[:, observed]
    ) / sd**2 * (vz - 1)
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        pd.Series({"a": 1}),
        2,
        model="OU",
        alpha=alpha,
        root_model=root_model,
        regime=regimes,
        priors=dict(
            root_mean=0.1,
            root_sd=1.2,
            optimum_mean={0: 0.2, 1: -0.3},
            optimum_sd={0: 0.7, 1: 0.9},
        ),
        sampler=sampler,
        nchains=4,
        nsteps=7000,
        burnin=1500,
        seed=3291,
    )
    assert fit.complete
    draws = np.concatenate(
        [
            fit.liability_draws,
            fit.optimum_draws[
                :, :, [fit.regime_labels.index(0), fit.regime_labels.index(1)]
            ],
        ],
        axis=2,
    )
    for i in range(draws.shape[2]):
        x = draws[:, :, i]
        mcse = chain_diagnostics(x)["mcse_mean"]
        assert abs(x.mean() - expected_mean[i]) < 6 * mcse + 1e-10
        for j in range(i, draws.shape[2]):
            product = x * draws[:, :, j]
            expected = expected_cov[i, j] + expected_mean[i] * expected_mean[j]
            mcse = chain_diagnostics(product)["mcse_mean"]
            assert abs(product.mean() - expected) < 6 * mcse + 1e-10, (root_model, i, j)
    # Root probability target from a separate one-dimensional conditional-normal
    # integral, while production conditional probabilities include all neighbors.
    from scipy.integrate import quad

    root = tree.nnodes - 1
    root_sd = np.sqrt(covariance[root, root])
    rho = covariance[root, observed] / (root_sd * sd)
    prob = quad(
        lambda z: norm.pdf(z) * norm.sf((lower - rho * z) / np.sqrt(1 - rho * rho)),
        -np.inf,
        -mu[root] / root_sd,
        epsabs=1e-11,
    )[0] / norm.sf(lower)
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        reconstructed = tree.pcm.infer_ancestral_states_discrete_threshold(
            pd.Series({"a": 1}), 2, model_fit=fit
        )
    row = reconstructed["probability_diagnostics"].loc[(root, 0)]
    assert abs(row["mean"] - prob) < 6 * row["mcse_mean"] + 1e-10
