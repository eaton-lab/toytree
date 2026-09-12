"""Independent PCM numerical validation."""

import numpy as np

import pandas as pd

import pytest

import toytree

from toytree.pcm.src.traits.fit_discrete_ctmc import DiscreteMarkovModelFit

from scipy.optimize import minimize_scalar

from validation.pcm_inference.references import (
    path_covariance,
    gaussian,
    enumerate_ctmc,
)

from toytree.pcm.src.traits.fit_continuous_ml import PCMContinuousMLModelFit

from toytree.pcm.src.traits import phylosignal_lambda as psl

from toytree.utils import ToytreeError



@pytest.mark.parametrize(
    "newick",
    [
        "((a:1,b:1):1,(c:1,d:1):1);",
        "(((a:1,b:2):1,c:3):2,d:1);",
        "(a:1,b:2,c:3,d:4);",
        "((a:0,b:1):1,c:2,d:3);",
    ],
)
def test_gaussian_reference_and_ancestral_conditioning(newick):
    tree = toytree.tree(newick)
    y = pd.Series([0.2, 0.3, 2.0, -1.0])
    C = path_covariance(tree)
    np.testing.assert_allclose(tree.pcm.get_vcv_matrix_from_tree(), C)
    expected = gaussian(y, C)
    fitter = PCMContinuousMLModelFit(tree, y)
    assert "shared_all" not in fitter.__dict__
    fit = fitter.fit_one("BM")
    assert fit.mu == pytest.approx(expected["beta"][0])
    assert fit.sigma2 == pytest.approx(expected["sigma2"])
    assert fit.log_likelihood == pytest.approx(expected["loglik"])
    means, variances = fitter._infer_node_states(fit)
    A = path_covariance(tree, all_nodes=True) * fit.sigma2
    cross = A[:, : tree.ntips]
    expected_mean = fit.mu + cross @ np.linalg.solve(
        A[: tree.ntips, : tree.ntips], y - fit.mu
    )
    expected_cov = A - cross @ np.linalg.solve(A[: tree.ntips, : tree.ntips], cross.T)
    np.testing.assert_allclose(means, expected_mean, atol=1e-12)
    np.testing.assert_allclose(variances, np.diag(expected_cov), atol=1e-12)
    assert variances.iloc[-1] == 0  # conditioned root, not parameter uncertainty



def test_singular_gaussian_has_no_hidden_jitter():
    tree = toytree.tree("((a:0,b:0):1,c:2);")
    with pytest.raises(ToytreeError, match="Singular"):
        tree.pcm.fit_continuous_ml(pd.Series([0.0, 1.0, 2.0]), model="BM")



def test_near_bm_kernels_and_bounds():
    tree = toytree.tree("((a:1,b:2):1,(c:1,d:3):2);")
    fitter = PCMContinuousMLModelFit(tree, pd.Series([0.2, 0.3, 2.0, -1.0]))
    V = path_covariance(tree)
    np.testing.assert_allclose(
        fitter._kernel_ou(V, fitter.t_tips, 1e-14), V, rtol=1e-12
    )
    np.testing.assert_allclose(fitter._kernel_eb(V, 1e-14), V, rtol=1e-12)
    for bounds in [(1, 1), (2, 1), (-1, 2), (0, np.inf)]:
        with pytest.raises(ToytreeError):
            PCMContinuousMLModelFit(tree, fitter.series, bounds_alpha=bounds)
    fit = fitter.fit_one("OU")
    for alpha in fitter.bounds_alpha:
        ref = gaussian(fitter.tip_values, fitter._kernel_ou(V, fitter.t_tips, alpha))
        assert fit.log_likelihood >= ref["loglik"] - 1e-7



@pytest.mark.parametrize("with_error", [False, True])
def test_pgls_dense_coefficients_likelihood_and_uncertainty(with_error):
    tree = toytree.tree("((a:1,b:2):1,(c:1,d:3):2,e:3,f:2);")
    y = np.array([0.2, 0.3, 2.0, -1.0, 0.8, 0.1])
    x = np.array([1.0, 2.0, 0.0, -1.0, 1.0, -0.5])
    X = np.column_stack([np.ones(6), x])
    data = pd.DataFrame({"y": y, "x": x}, index=tree.get_tip_labels())
    se = (
        pd.Series([0.1, 0.2, 0.3, 0.4, 0.2, 0.1], index=data.index)
        if with_error
        else None
    )
    fit = tree.pcm.pgls("y~x", data=data, lambda_=0.7, y_stderr=se)
    V = path_covariance(tree) / tree.treenode.height
    V = 0.7 * V + 0.3 * np.diag(np.diag(V))
    if with_error:

        def objective(rate):
            return -gaussian(y, rate * V + np.diag(se**2), X, profile_scale=False)[
                "loglik"
            ]

        opt = minimize_scalar(objective, bounds=(0, 10), method="bounded")
        ref = gaussian(y, opt.x * V + np.diag(se**2), X, profile_scale=False)
        covariance = np.linalg.inv(ref["information"])
        assert fit.sigma2 == pytest.approx(opt.x, rel=1e-4)
    else:
        ref = gaussian(y, V, X)
        covariance = (
            np.linalg.inv(ref["information"]) * ref["quad"] / (len(y) - X.shape[1])
        )
    np.testing.assert_allclose(fit.params, ref["beta"], rtol=1e-4)
    np.testing.assert_allclose(fit.vcov, covariance, rtol=1e-4)
    assert fit.log_likelihood == pytest.approx(ref["loglik"], abs=1e-7)



def test_failed_model_weights_and_undefined_aicc():
    from toytree.pcm.src.traits.aic_table import PCMModelResult, aic_table

    good = PCMModelResult("good", -10.0, 2)
    bad = PCMModelResult("bad", 100.0, 2)
    bad.converged = False
    impossible = PCMModelResult("impossible", -np.inf, 2)
    table = aic_table([good, bad, impossible], nobs=3).set_index("model")
    assert table.loc["good", "weight_AIC"] == 1
    assert table.loc["bad", "weight_AIC"] == 0
    assert np.isinf(table.AICc).all()
    assert table.weight_AICc.isna().all()
    assert not table.AICc_defined.any()



def test_ancestral_lambda_covariance_matches_transformed_tree():
    from toytree.pcm.src.phylolinalg.pgls_infer import _lambda_transform_allnodes

    tree = toytree.tree("((a:2,b:2):1,(c:2,d:2):1);")
    for lam in [0.0, 0.5, 1.0, 1.5]:
        transformed = tree.copy()
        for node in transformed[:-1]:
            node._dist = (
                lam * node.dist if not node.is_leaf() else node.dist + (1 - lam) * 1
            )
        transformed._update()
        expected = path_covariance(transformed, all_nodes=True)
        actual = _lambda_transform_allnodes(
            path_covariance(tree, all_nodes=True), lam, tree.ntips
        )
        np.testing.assert_allclose(actual, expected)
        assert np.linalg.eigvalsh(actual).min() >= -1e-12
