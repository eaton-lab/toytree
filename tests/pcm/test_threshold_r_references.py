"""Known-cut posterior checks against R mvtnorm Gaussian rectangles."""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _fit
from validation.pcm_inference.research.threshold.fit import _fit as research_fit
from validation.pcm_inference.threshold_references import star_root_moments

FIXTURES = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
CASES = pd.read_csv(FIXTURES / "r_threshold_cases.csv").set_index("case")
TRAITS = pd.read_csv(FIXTURES / "r_threshold_traits.csv")
POSTERIORS = pd.read_csv(FIXTURES / "r_threshold_posteriors.csv")


def test_r_rectangle_resolution_and_category_normalization():
    """Increasing deterministic Miwa resolution stabilizes the reference values."""
    np.testing.assert_allclose(
        CASES.probability, CASES.miwa512_probability, rtol=0, atol=2e-9
    )
    np.testing.assert_allclose(
        POSTERIORS.posterior, POSTERIORS.miwa512_posterior, rtol=0, atol=2e-7
    )
    totals = POSTERIORS.groupby(["case", "node"]).posterior.sum()
    np.testing.assert_allclose(totals, 1.0, rtol=0, atol=2e-7)


def test_r_star_evidence_matches_independent_python_integral():
    """Independent scalar quadrature checks R's root prior and category bounds."""
    row = CASES.loc["star_binary"]
    expected = star_root_moments(
        [0.2, 0.7, 1.4], [0, 1, 1], [0.0], root_mean=row.root_mean, root_sd=row.root_sd
    )
    assert row.probability == pytest.approx(expected["probability"], abs=2e-9, rel=0)
    rows = POSTERIORS[(POSTERIORS.case == "star_binary") & (POSTERIORS.node == "a|b|c")]
    for _, observed in rows.iterrows():
        interval = (-np.inf, 0.0) if observed.state == 0 else (0.0, np.inf)
        reference = star_root_moments(
            [0.2, 0.7, 1.4],
            [0, 1, 1],
            [0.0],
            root_mean=row.root_mean,
            root_sd=row.root_sd,
            root_interval=interval,
        )
        assert observed.posterior == pytest.approx(
            reference["probability"] / expected["probability"], abs=2e-7, rel=0
        )


@pytest.mark.parametrize(
    "sampler",
    [
        "gibbs",
        "blocked",
        pytest.param("collapsed", marks=pytest.mark.threshold_research),
    ],
)
@pytest.mark.parametrize("case", CASES.index)
def test_threshold_mcmc_probabilities_match_r_gaussian_rectangles(case, sampler):
    """Compare posteriors within MCSE, with matching cuts, root and observations."""
    row = CASES.loc[case]
    tree = toytree.tree(row.newick)
    identities = {"|".join(sorted(node.get_leaf_names())): node.idx for node in tree}
    observed = TRAITS[TRAITS.case == case]
    data = pd.Series(
        {
            identities[r.node]: np.nan if r.state < 0 else int(r.state)
            for _, r in observed.iterrows()
        },
        name="X",
    )
    cuts = [float(x) for x in row.thresholds.split(";")]
    fixed_root = row.root_mean if row.root_sd == 0 else None
    priors = dict(root_mean=row.root_mean, root_sd=row.root_sd or 2.0)
    model = ThresholdTreeModel(
        tree,
        data,
        len(cuts) + 1,
        thresholds=cuts,
        root_state=fixed_root,
        priors=priors,
    )
    if sampler == "collapsed":
        model._collapsed_terminal = True
    fit = (research_fit if sampler == "collapsed" else _fit)(
        model,
        thin=1,
        nchains=4,
        nsteps=6000,
        burnin=1000,
        seed=17431,
        sampler="gibbs" if sampler == "collapsed" else sampler,
    )
    assert fit.complete
    active = fit.diagnostics[~fit.diagnostics.fixed]
    assert (active.rhat < 1.03).all()
    assert (active.ess_mean > 400).all()
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Threshold chains need further mixing"
        )
        result = tree.pcm.infer_ancestral_states_discrete_threshold(
            data, len(cuts) + 1, model_fit=fit
        )
    for _, reference in POSTERIORS[POSTERIORS.case == case].iterrows():
        node = identities[reference.node]
        diagnostic = result["probability_diagnostics"].loc[(node, reference.state)]
        probability = diagnostic["mean"]
        if diagnostic.fixed:
            assert probability == pytest.approx(reference.posterior, abs=2e-7, rel=0)
        else:
            assert np.isfinite(diagnostic.mcse_mean)
            assert (
                abs(probability - reference.posterior) < 6 * diagnostic.mcse_mean + 2e-7
            )
