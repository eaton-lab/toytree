"""OU ancestral probabilities and quantiles against independent R integrals."""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src._shared._mcmc_diagnostics import chain_diagnostics

FIXTURES = Path(__file__).parents[2] / "validation/pcm_inference/fixtures"
CASES = pd.read_csv(FIXTURES / "r_threshold_ou_cases.csv").set_index("case")
TRAITS = pd.read_csv(FIXTURES / "r_threshold_ou_traits.csv")
POSTERIORS = pd.read_csv(FIXTURES / "r_threshold_ou_posteriors.csv")
QUANTILES = pd.read_csv(FIXTURES / "r_threshold_ou_quantiles.csv")


def test_r_resolution_is_stable():
    """Doubling deterministic Miwa resolution bounds reference integration error."""
    np.testing.assert_allclose(
        CASES.probability, CASES.miwa512_probability, atol=2e-9, rtol=0
    )
    np.testing.assert_allclose(
        POSTERIORS.posterior, POSTERIORS.miwa512_posterior, atol=2e-7, rtol=0
    )
    np.testing.assert_allclose(QUANTILES.q, QUANTILES.cdf512, atol=2e-7, rtol=0)


@pytest.mark.parametrize("case", CASES.index)
def test_ou_reconstruction_matches_r(case):
    """Paired posterior draws and both probability estimators match fixed targets."""
    row = CASES.loc[case]
    tree = toytree.tree(row.newick)
    identities = {"|".join(sorted(n.get_leaf_names())): n.idx for n in tree}
    traits = TRAITS[TRAITS.case == case]
    data = pd.Series(
        {identities[r.node]: int(r.state) for r in traits.itertuples() if r.state >= 0}
    )
    regime = pd.Series({identities[r.node]: r.regime for r in traits.itertuples()})
    optima = {"A": row.optimum_A}
    if np.isfinite(row.optimum_B):
        optima["B"] = row.optimum_B
    root = (
        dict(root_state=row.root_mean)
        if row.root_sd == 0
        else dict(
            root_model="prior",
            priors=dict(root_mean=row.root_mean, root_sd=row.root_sd),
        )
    )
    cuts = [float(x) for x in row.thresholds.split(";")]
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        len(cuts) + 1,
        model="OU",
        alpha=row.alpha,
        optimum=optima,
        regime=regime,
        thresholds=cuts,
        **root,
        nchains=4,
        nsteps=6000,
        burnin=1000,
        seed=32171,
    )
    assert fit.complete
    for method in ["conditional", "indicator"]:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            asr = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, len(cuts) + 1, model_fit=fit, probability_method=method
            )
        for reference in POSTERIORS[POSTERIORS.case == case].itertuples():
            diagnostic = asr["probability_diagnostics"].loc[
                (identities[reference.node], reference.state)
            ]
            allowance = 2e-7 if diagnostic.fixed else 6 * diagnostic.mcse_mean + 2e-7
            assert abs(diagnostic["mean"] - reference.posterior) <= allowance
    for reference in QUANTILES[QUANTILES.case == case].itertuples():
        draws = fit.get_liability_draws([identities[reference.node]])[:, :, 0]
        indicator = (draws <= reference.value).astype(float)
        diagnostic = chain_diagnostics(indicator)
        assert abs(indicator.mean() - reference.q) < 6 * diagnostic["mcse_mean"] + 2e-7
