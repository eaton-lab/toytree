"""Independent numerical and input-contract regressions for PCM inference."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.discrete.fit_discrete_ctmc import DiscreteMarkovModelFit


def test_k_reordered_labeled_observations():
    """Trait identities, including integer node indices, determine alignment."""
    tree = toytree.tree("((a:1,b:2):1,(c:1,d:3):2);")
    values = pd.Series([0.2, 0.3, 2.0, -1.0], index=tree.get_tip_labels())
    expected = tree.pcm.phylogenetic_signal_k(values, nsims=0)["K"]
    assert tree.pcm.phylogenetic_signal_k(values.iloc[[2, 0, 3, 1]], nsims=0)[
        "K"
    ] == pytest.approx(expected)
    values.index = range(tree.ntips)
    assert tree.pcm.phylogenetic_signal_k(values.iloc[[2, 0, 3, 1]], nsims=0)[
        "K"
    ] == pytest.approx(expected)


def test_ctmc_large_star_has_unclipped_log_likelihood():
    """A 1200-tip star has an analytic likelihood below floating-point range."""
    n = 1200
    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(n)) + ");")
    data = pd.Series(np.arange(n) % 2)
    fitter = DiscreteMarkovModelFit(
        tree, data, 2, "ER",
        fixed_rates=np.array([[0.0, 1.0], [1.0, 0.0]]), state_labels=[0, 1],
    )
    same = (1 + np.exp(-2)) / 2
    diff = (1 - np.exp(-2)) / 2
    expected = n / 2 * (np.log(same) + np.log(diff))
    assert -fitter._neg_log_likelihood(np.empty(0)) == pytest.approx(expected)


from scipy.optimize import minimize_scalar
from validation.inference_cleanup.import_snapshot import load_snapshot
path_covariance = load_snapshot('validation.pcm_inference.references').path_covariance
gaussian = load_snapshot('validation.pcm_inference.references').gaussian
enumerate_ctmc = load_snapshot('validation.pcm_inference.references').enumerate_ctmc
from toytree.pcm.src.continuous.fit_continuous_ml import PCMContinuousMLModelFit
from toytree.pcm.src.signal import phylosignal_lambda as psl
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


@pytest.mark.parametrize("model", ["ER", "SYM", "ARD"])
@pytest.mark.parametrize(
    "missing,internal", [(False, False), (True, False), (True, True)]
)
def test_ctmc_enumeration(model, missing, internal):
    tree = toytree.tree("((a:.2,b:.7):.4,c:1);")
    rates = np.array([[0.0, 0.3], [0.9 if model == "ARD" else 0.3, 0.0]])
    observations = {0: 0, 1: 1, 2: 1}
    if missing:
        observations.pop(1)
    if internal:
        observations[3] = 0
    fitter = DiscreteMarkovModelFit(
        tree,
        pd.Series(observations),
        2,
        model,
        fixed_rates=rates,
        root_prior=[0.8, 0.2],
        state_labels=[0, 1],
    )
    fit = fitter.fit()
    expected, post = enumerate_ctmc(tree, fit.qmatrix, [0.8, 0.2], observations)
    assert fit.log_likelihood == pytest.approx(expected, abs=1e-12)
    got, _ = fitter._compute_node_posteriors(fit.qmatrix, fit.root_prior)
    np.testing.assert_allclose(got, post, atol=1e-12)


def test_large_star_posteriors_and_impossibility():
    n = 1200
    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(n)) + ");")
    fitter = DiscreteMarkovModelFit(
        tree,
        pd.Series(np.arange(n) % 2),
        2,
        "ER",
        fixed_rates=np.array([[0.0, 1.0], [1.0, 0.0]]), state_labels=[0, 1],
    )
    fit = fitter.fit()
    prob, _ = fitter._compute_node_posteriors(fit.qmatrix, fit.root_prior)
    np.testing.assert_allclose(prob.sum(axis=1), 1)
    np.testing.assert_allclose(prob.iloc[-1], [0.5, 0.5])
    impossible = DiscreteMarkovModelFit(
        toytree.tree("(a:0,b:0);"),
        pd.Series([0, 1]),
        2,
        "ER",
        fixed_rates=np.zeros((2, 2)), state_labels=[0, 1],
    )
    fit = impossible.fit()
    assert fit.log_likelihood == -np.inf and not fit.converged


@pytest.mark.parametrize(
    "method", ["k", "lambda", "continuous", "discrete", "pic", "pgls", "pglm", "matrix"]
)
@pytest.mark.parametrize("branch", [-1.0, np.nan, np.inf])
def test_invalid_branches_rejected_before_transform(method, branch):
    tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
    tree[0]._dist = branch
    x = pd.Series([0.1, 0.3, 0.2, 0.9])
    data = pd.DataFrame({"x": x, "y": [0.2, 0.8, 0.3, 0.1]})
    calls = {
        "k": lambda: tree.pcm.phylogenetic_signal_k(x, nsims=0),
        "lambda": lambda: tree.pcm.phylogenetic_signal_lambda(x),
        "continuous": lambda: tree.pcm.fit_continuous_ml(x, model="BM"),
        "discrete": lambda: tree.pcm.fit_discrete_ctmc(
            pd.Series([0, 1, 0, 1]), nstates=2, model="ER"
        ),
        "pic": lambda: tree.pcm.get_phylogenetic_independent_contrasts(x),
        "pgls": lambda: tree.pcm.pgls("y~x", data=data),
        "pglm": lambda: tree.pcm.pglm("y~x", data=data),
        "matrix": lambda: tree.pcm.pgls_matrix("y~x", data=data),
    }
    with pytest.raises((ToytreeError, ValueError), match="finite|non-negative"):
        calls[method]()


@pytest.mark.parametrize("index", [["a", "a", "c", "d"], [0, "a", "c", "d"]])
def test_duplicate_identity_rejected(index):
    tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
    data = pd.Series([0.1, 0.2, 0.3, 0.9], index=index)
    for call in [
        lambda: tree.pcm.phylogenetic_signal_k(data, nsims=0),
        lambda: tree.pcm.fit_continuous_ml(data, model="BM"),
        lambda: tree.pcm.fit_discrete_ctmc(data, nstates=2, model="ER"),
    ]:
        with pytest.raises(ToytreeError, match="unique|same node"):
            call()


def test_singular_gaussian_has_no_hidden_jitter():
    tree = toytree.tree("((a:0,b:0):1,c:2);")
    with pytest.raises(ToytreeError, match="Singular"):
        tree.pcm.fit_continuous_ml(pd.Series([0.0, 1.0, 2.0]), model="BM")


def test_k_seed_and_finite_permutation_correction():
    tree = toytree.tree("((a:1,b:1):3,(c:1,d:1):3);")
    y = pd.Series([0.0, 0.01, 10.0, 10.01])
    one = tree.pcm.phylogenetic_signal_k(y, nsims=1, seed=3)
    assert one["P-value"] in [0.5, 1.0]
    a = tree.pcm.phylogenetic_signal_k(y, nsims=31, seed=22)
    b = tree.pcm.phylogenetic_signal_k(y.iloc[::-1], nsims=31, seed=22)
    assert a == b
    for invalid in [-1, True, 1.2]:
        with pytest.raises((ToytreeError, ValueError)):
            tree.pcm.phylogenetic_signal_k(y, nsims=invalid)


def test_signal_error_is_absolute_gaussian_covariance():
    tree = toytree.tree("((a:1,b:2):1,(c:1,d:3):2);")
    y = np.array([0.2, 0.3, 2.0, -1.0])
    error = np.array([0.1, 0.5, 0.2, 0.8])
    V = path_covariance(tree)
    lam = 0.7
    rate = 0.4
    C = rate * (lam * V + (1 - lam) * np.diag(np.diag(V))) + np.diag(error**2)
    ref = gaussian(y, C, profile_scale=False)
    assert psl._likelihood_λ_w_se(
        (lam, rate), V, y, np.diag(error**2)
    ) == pytest.approx(-ref["loglik"])
    labeled = pd.Series(y, index=tree.get_tip_labels())
    se = pd.Series(error, index=tree.get_tip_labels())
    a = tree.pcm.phylogenetic_signal_lambda(labeled, error=se, intervals=4)
    b = tree.pcm.phylogenetic_signal_lambda(
        labeled.iloc[::-1], error=se.iloc[::-1], intervals=4
    )
    assert a == b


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
    from toytree.pcm.src._shared.aic_table import PCMModelResult, aic_table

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


def test_stored_r_references():
    from pathlib import Path

    root = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    refs = pd.read_csv(root / "r_reference_values.csv")
    for row in pd.read_csv(root / "r_trees.csv").itertuples():
        tree = toytree.tree(row.newick)
        y = pd.Series([0.2, 0.3, 2.0, -1.0])
        se = np.array([0.1, 0.2, 0.3, 0.4])
        f = PCMContinuousMLModelFit(tree, y)
        V = path_covariance(tree)
        pic = tree.pcm.get_phylogenetic_independent_contrasts(y)
        sq = np.sort(pic["contrast"].to_numpy() ** 2)
        K = tree.pcm.phylogenetic_signal_k(y, nsims=0)
        Kse = tree.pcm.phylogenetic_signal_k(y, error=se, nsims=0)
        for ref in refs.loc[refs.tree == row.name].itertuples():
            tol = 1e-9
            if ref.method == "ape_pic":
                got = sq[int(ref.stat.split("_")[1]) - 1]
            elif ref.method == "phytools_K":
                got = K["K"]
            elif ref.method == "phytools_K_se":
                got = Kse[{"logL": "log-likelihood"}.get(ref.stat, ref.stat)]
                tol = 1e-4
            elif ref.method.startswith("phytools_lambda"):
                lam = float(ref.stat.split("_")[1])
                got = (
                    -psl._likelihood_λ_w_se((lam, 0.7), V, y, np.diag(se**2))
                    if ref.method.endswith("_se")
                    else -psl._likelihood_λ(lam, V, y)
                )
            else:
                model = ref.method.split("_")[1]
                C = {
                    "BM": V,
                    "OU": f._kernel_ou(V, f.t_tips, 0.4),
                    "EB": f._kernel_eb(V, -0.2),
                }[model] * 0.7
                residual = y.to_numpy() - 0.3
                got = -0.5 * (
                    len(y) * np.log(2 * np.pi)
                    + np.linalg.slogdet(C)[1]
                    + residual @ np.linalg.solve(C, residual)
                )
            assert got == pytest.approx(ref.value, abs=tol), (
                row.name,
                ref.method,
                ref.stat,
            )


@pytest.mark.parametrize(
    "family,link,params,y",
    [
        ("binomial", "logit", None, [0, 0, 1, 0, 1, 1, 1, 0]),
        ("poisson", "log", None, [0, 1, 2, 1, 4, 2, 5, 3]),
        ("negative_binomial", "log", {"alpha": 0.7}, [0, 1, 2, 1, 4, 2, 5, 3]),
        ("gamma", "log", {"dispersion": 0.4}, [0.2, 0.5, 0.7, 1.0, 1.5, 2.0, 0.8, 3.0]),
        ("beta", "logit", {"phi": 8.0}, [0.1, 0.3, 0.2, 0.6, 0.7, 0.5, 0.8, 0.9]),
    ],
)
def test_pglm_family_density_and_final_information(family, link, params, y):
    from scipy import stats

    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(8)) + ");")
    x = np.linspace(-1, 1, 8)
    data = pd.DataFrame({"x": x, "y": y}, index=tree.get_tip_labels())
    fit = tree.pcm.pglm(
        "y~x", data=data, family=family, link=link, family_params=params, lambda_=0
    )
    mu = fit.fitted_mean.to_numpy()
    X = np.column_stack([np.ones(8), x])
    if family == "binomial":
        ll = stats.bernoulli.logpmf(y, mu).sum()
        W = mu * (1 - mu)
    elif family == "poisson":
        ll = stats.poisson.logpmf(y, mu).sum()
        W = mu
    elif family == "negative_binomial":
        ll = stats.nbinom.logpmf(y, 1 / 0.7, 1 / (1 + 0.7 * mu)).sum()
        W = mu / (1 + 0.7 * mu)
    elif family == "gamma":
        ll = stats.gamma.logpdf(y, 1 / 0.4, scale=0.4 * mu).sum()
        W = np.full(8, 1 / 0.4)
    else:
        ll = stats.beta.logpdf(y, mu * 8, (1 - mu) * 8).sum()
        W = 9 * mu * (1 - mu)
    info = X.T @ (W[:, None] * X)
    assert fit.log_likelihood == pytest.approx(ll, abs=1e-8)
    np.testing.assert_allclose(fit.vcov, np.linalg.inv(info), rtol=1e-8, atol=1e-12)
    expected = ll + 0.5 * np.linalg.slogdet(info)[1] if fit.firth else ll
    assert fit.penalized_log_likelihood == pytest.approx(expected, abs=1e-8)


@pytest.mark.parametrize(
    "control",
    [
        {"max_iter": 0},
        {"max_iter": 1.5},
        {"max_iter": True},
        {"tol": 0},
        {"tol": np.inf},
    ],
)
def test_pglm_invalid_iteration_controls(control):
    tree = toytree.rtree.unittree(8, seed=2)
    data = pd.DataFrame({"x": np.arange(8), "y": [0, 1] * 4})
    with pytest.raises(ToytreeError):
        tree.pcm.pglm("y~x", data=data, lambda_=0, **control)


@pytest.mark.parametrize("method", ["pgls", "pgls_matrix", "pglm"])
def test_regression_rejects_rank_deficiency(method):
    tree = toytree.rtree.unittree(8, seed=2)
    data = pd.DataFrame(
        {
            "x": np.arange(8),
            "z": np.arange(8) * 2,
            "y": [0.2, 0.1, 0.5, 0.4, 0.8, 0.3, 0.9, 0.7],
        }
    )
    if method == "pglm":
        data.y = [0, 1] * 4
    with pytest.raises(ToytreeError, match="rank deficient"):
        getattr(tree.pcm, method)("y~x+z", data=data, lambda_=0)


def test_ancestral_lambda_covariance_matches_transformed_tree():
    from toytree.pcm.src.regression.pgls_infer import _lambda_transform_allnodes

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
