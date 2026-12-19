"""Matched mvMORPH 1.2.1 fixed-covariance likelihood and marginal ASR fixtures."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.continuous._multivariate_gaussian import profile_block_mean
from toytree.pcm.src.continuous.fit_multivariate_continuous_ml import (
    MultivariateGaussianModel,
)

FIXTURES = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
CASES = pd.read_csv(FIXTURES / "r_multivariate_cases.csv")
ANCESTORS = pd.read_csv(FIXTURES / "r_multivariate_ancestors.csv")


@pytest.mark.parametrize("row", list(CASES.itertuples(index=False)), ids=CASES.case)
def test_matched_mvmorph_likelihoods_and_ancestral_marginal_moments(row):
    """Compare conventions explicitly; fixed-root OU also fixes the optimum in R."""
    tree = toytree.tree(row.newick)
    for node in tree[:-1]:
        node._dist *= row.units
    tree._update()
    data = pd.DataFrame(
        {
            "length": [0.1, -0.3, 1.2, 0.7, -0.4, 1.4],
            "mass": [-0.5, 0.2, 0.7, 1.1, -0.2, 0.4],
        },
        index=list("abcdef"),
    )
    process = "BM" if row.process == "BM" else "OU"
    selection = "diagonal" if row.process == "OU_diagonal" else "scalar"
    root = np.array([row.root1, row.root2])
    optimum = np.array([row.optimum1, row.optimum2])
    error = None
    if row.error:
        variances = np.linspace(0.01, 0.12, 12).reshape((6, 2), order="F")
        error = {name: np.diag(value) for name, value in zip(data.index, variances)}
    model = MultivariateGaussianModel(
        tree,
        data,
        process,
        error,
        root if row.fixed_root else None,
        selection,
        (0.0, 20.0),
    )
    diffusion = np.array([[row.R11, row.R12], [row.R12, row.R22]])
    alpha = np.array([row.alpha1, row.alpha2])
    scaled_diffusion = (
        diffusion / model.scales[:, None] / model.scales[None, :] * model.time_scale
    )
    scaled_alpha = alpha * model.time_scale
    if process == "OU" and row.fixed_root:
        # These R likelihood fixtures fix both mean vectors. They validate the
        # Gaussian model, not optimization of theta with a known numeric root.
        prior = (
            model.mean_weights(scaled_alpha)[: tree.ntips]
            * (optimum - model.origin)
            / model.scales
        )
        evaluated = profile_block_mean(
            model.z.ravel(),
            model.covariance(scaled_diffusion, scaled_alpha),
            np.empty((12, 0)),
            prior.ravel(),
        )
        likelihood = evaluated["log_likelihood"] - model.jacobian
    else:
        evaluated = model.evaluate(scaled_diffusion, scaled_alpha)
        likelihood = evaluated["log_likelihood"]
        np.testing.assert_allclose(
            model.origin + evaluated["root"] * model.scales, root, atol=1e-9, rtol=0
        )
    assert likelihood == pytest.approx(row.log_likelihood, abs=1e-9, rel=0)
    means, covariance = model.condition(diffusion, root, alpha, optimum)
    for reference in ANCESTORS[ANCESTORS.case == row.case].itertuples(index=False):
        node = tree.get_mrca_node(*reference.clade.split("|"))
        np.testing.assert_allclose(
            means[node.idx], [reference.mean1, reference.mean2], atol=1e-9, rtol=0
        )
        np.testing.assert_allclose(
            np.diag(covariance[node.idx]),
            [reference.var1, reference.var2],
            atol=1e-9,
            rtol=0,
        )
