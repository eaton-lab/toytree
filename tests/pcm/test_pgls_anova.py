"""Independent references and contracts for Gaussian phylogenetic ANOVA."""

import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import f as f_distribution
from scipy.stats import f_oneway

import toytree
from toytree.pcm.src.regression import pgls_anova as anova_module
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
path_covariance = load_snapshot('validation.pcm_inference.references').path_covariance


def test_pgls_singular_lambda_boundary_is_not_a_converged_fit():
    """A singular endpoint must not win ML and produce NaN standard errors."""
    tree = toytree.rtree.unittree(32, seed=123)
    rng = np.random.default_rng(12)
    data = pd.DataFrame(
        {
            "y": rng.normal(size=32),
            "group": np.tile(["a", "b", "c", "d"], 8),
            "x": rng.normal(size=32),
        },
        index=tree.get_tip_labels(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        fit = tree.pcm.pgls("y ~ C(group) + x", data=data)
    assert fit.converged
    assert np.isfinite(fit.bse).all()
    assert np.linalg.eigvalsh(fit.vcov).min() > 0
    assert fit.lambda_ < fit.lambda_bounds[1]
    with pytest.raises(
        (ToytreeError, np.linalg.LinAlgError),
        match="[Ss]ingular|[Pp]ositive|pruning variance",
    ):
        tree.pcm.pgls("y ~ C(group) + x", data=data, lambda_=fit.lambda_bounds[1])


@pytest.fixture
def example():
    tree = toytree.rtree.unittree(18, seed=8)
    rng = np.random.default_rng(120)
    data = pd.DataFrame(
        {
            "group": np.tile(["A", "B", "C"], 6),
            "x": rng.normal(size=18),
            "y": rng.normal(size=18),
        },
        index=tree.get_tip_labels(),
    )
    return tree, data


def dense_fit(y, X, covariance):
    """Whiten with an independently constructed path covariance and use QR."""
    L = cholesky(covariance, lower=True)
    a = solve_triangular(L, X, lower=True)
    b = solve_triangular(L, y, lower=True)
    q, r = np.linalg.qr(a, mode="reduced")
    beta = np.linalg.solve(r, q.T @ b)
    residual = b - a @ beta
    return beta, float(residual @ residual)


@pytest.mark.parametrize("lambda_", [0.0, 0.6, 1.0])
def test_adjusted_terms_against_dense_reference(example, lambda_):
    tree, data = example
    result = tree.pcm.pgls_anova("y ~ C(group) + x", data=data, lambda_=lambda_)
    X = np.column_stack([np.ones(18), data.group == "B", data.group == "C", data.x])
    C = path_covariance(tree) / tree.treenode.height
    C = lambda_ * C + (1 - lambda_) * np.diag(np.diag(C))
    beta, rss = dense_fit(data.y, X, C)
    np.testing.assert_allclose(result.full_fit.params, beta, atol=1e-10)
    for term, keep in [("C(group)", [0, 3]), ("x", [0, 1, 2])]:
        _, null_rss = dense_fit(data.y, X[:, keep], C)
        df = X.shape[1] - len(keep)
        expected = ((null_rss - rss) / df) / (rss / 14)
        row = result.table.loc[term]
        assert row.statistic == pytest.approx(expected, abs=1e-10)
        assert row.pvalue == pytest.approx(f_distribution.sf(expected, df, 14))
        assert row.df == df and row.df_resid == 14
        assert row.method == "f" and row.status == "ok"
    assert result.null_statistics.empty
    assert "<table" in result._repr_html_()
    assert isinstance(
        toytree.pcm.pgls_anova(tree, "y ~ x", data, lambda_=lambda_),
        toytree.pcm.PCMPGLSAnovaResult,
    )


def test_ordinary_anova_and_squared_t(example):
    tree, data = example
    data.loc[data.index[:3], "group"] = "B"  # unbalanced groups
    out = tree.pcm.pgls_anova("y ~ C(group)", data, lambda_=0)
    expected = f_oneway(
        *(data.loc[data.group == level, "y"] for level in sorted(data.group.unique()))
    )
    assert out.table.iloc[0].statistic == pytest.approx(expected.statistic)
    assert out.table.iloc[0].pvalue == pytest.approx(expected.pvalue)
    data["group"] = np.where(data.group == "A", "A", "B")
    out = tree.pcm.pgls_anova("y ~ C(group)", data, lambda_=0.7)
    assert out.table.iloc[0].statistic == pytest.approx(
        (out.full_fit.params.iloc[1] / out.full_fit.bse.iloc[1]) ** 2
    )


def test_invariances(example):
    tree, data = example
    expected = tree.pcm.pgls_anova("y ~ C(group) + x", data, lambda_=0.7)
    for modified in [data.iloc[::-1], data.set_axis(range(tree.ntips))]:
        out = tree.pcm.pgls_anova("y ~ x + C(group)", modified, lambda_=0.7)
        np.testing.assert_allclose(
            out.table.sort_index().statistic, expected.table.sort_index().statistic
        )
    recoded = data.copy()
    recoded.group = pd.Categorical(recoded.group, categories=["C", "A", "B"])
    out = tree.pcm.pgls_anova("y ~ C(group) + x", recoded, lambda_=0.7)
    np.testing.assert_allclose(out.table.statistic, expected.table.statistic)
    scaled = tree.mod.edges_scale_to_root_height(100)
    out = scaled.pcm.pgls_anova("y ~ C(group) + x", data, lambda_=0.7)
    np.testing.assert_allclose(out.table.statistic, expected.table.statistic)


def test_explicit_interaction_and_common_observations(example):
    tree, data = example
    data = data.copy()
    data.loc[data.index[0], "x"] = np.nan
    result = tree.pcm.pgls_anova(
        "y ~ C(group) * x", data, reduced_formula="y ~ C(group) + x", lambda_=0.5
    )
    assert result.table.loc["comparison", "df"] == 2
    assert result.full_fit.nobs == 17
    assert result.reduced_fits["comparison"].nobs == 17
    assert result.dropped_tips == (data.index[0],)
    retained = data.dropna()
    X = np.column_stack(
        [
            np.ones(17),
            retained.group == "B",
            retained.group == "C",
            retained.x,
            (retained.group == "B") * retained.x,
            (retained.group == "C") * retained.x,
        ]
    )
    C = path_covariance(tree) / tree.treenode.height
    C = (0.5 * C + 0.5 * np.diag(np.diag(C)))[1:, 1:]
    _, rssf = dense_fit(retained.y, X, C)
    _, rssr = dense_fit(retained.y, X[:, :4], C)
    assert result.table.iloc[0].statistic == pytest.approx(
        ((rssr - rssf) / 2) / (rssf / 11)
    )


@pytest.mark.parametrize(
    "newick",
    [
        "((a:1,b:2):1,(c:2,d:1):2,e:3,f:4);",
        "(a:1,b:2,c:3,d:2,e:1,f:4);",
        "((a:0,b:1):1,c:2,d:3,e:1,f:2);",
    ],
)
def test_nonultrametric_polytomy_and_zero_edges(newick):
    tree = toytree.tree(newick)
    data = pd.DataFrame(
        {"y": [0.1, 1.3, -0.2, 0.8, 1.1, -0.9], "x": [0, 1, 0, 1, 0, 1]},
        index=tree.get_tip_labels(),
    )
    result = tree.pcm.pgls_anova("y ~ x", data, lambda_=0.6)
    assert np.isfinite(result.table.statistic).all()


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"method": "f"}, "fixed lambda"),
        ({"method": "bad"}, "method"),
        ({"formula": "y ~ C(group)*x", "lambda_": 1}, "Interaction"),
        ({"formula": "y ~ 0 + x", "lambda_": 1}, "intercept"),
        ({"formula": "y ~ 1", "lambda_": 1}, "no non-intercept"),
        ({"reduced_formula": "y ~ C(group) + x", "lambda_": 1}, "fewer coefficients"),
        ({"reduced_formula": "y ~ I(x**2)", "lambda_": 1}, "nested"),
        ({"reduced_formula": "x ~ 1", "lambda_": 1}, "same response"),
        ({"method": "bootstrap", "nsims": 0}, "positive integer"),
        ({"method": "bootstrap", "nsims": True}, "positive integer"),
        ({"method": "bootstrap", "seed": -1}, "non-negative"),
        (
            {"lambda_": 1, "method": "f", "y_stderr": {i: 0.1 for i in range(18)}},
            "zero measurement",
        ),
    ],
)
def test_rejected_requests(example, kwargs, match):
    tree, data = example
    params = {"formula": "y ~ C(group) + x", "data": data, **kwargs}
    with pytest.raises((ToytreeError, ValueError), match=match):
        tree.pcm.pgls_anova(**params)


def test_bootstrap_reproducibility_correction_and_ml_variance(example):
    tree, data = example
    kwargs = dict(lambda_=0.7, method="bootstrap", nsims=29, seed=132)
    a = tree.pcm.pgls_anova("y ~ C(group) + x", data, **kwargs)
    b = tree.pcm.pgls_anova("y ~ x + C(group)", data.iloc[::-1], **kwargs)
    np.testing.assert_allclose(
        a.null_statistics.sort_index(axis=1),
        b.null_statistics.sort_index(axis=1),
        atol=1e-10,
    )
    for term in a.table.index:
        assert (
            a.table.loc[term, "pvalue"]
            == ((a.null_statistics[term] >= a.table.loc[term, "statistic"]).sum() + 1)
            / 30
        )
        fit = a.reduced_fits[term]
        assert a.diagnostics.loc[term, "sigma2_null_ml"] == pytest.approx(
            fit.sigma2 * (fit.nobs - len(fit.params)) / fit.nobs
        )
    assert not a.bootstrap_failures.shape[0]


def test_bootstrap_failures_are_retained(example, monkeypatch):
    tree, data = example
    calls = []

    def fake(full, reduced, y, lam):
        calls.append(1)
        if len(calls) == 2:
            raise ToytreeError("deliberate replicate failure")
        return 0.0

    monkeypatch.setattr(anova_module, "_fit_pair", fake)
    result = tree.pcm.pgls_anova(
        "y ~ x", data, method="bootstrap", lambda_=1, nsims=4, seed=1
    )
    assert len(calls) == 4
    assert np.isnan(result.table.iloc[0].pvalue)
    assert result.table.iloc[0].status == "bootstrap_failed"
    assert result.diagnostics.iloc[0].failed == 1
    assert np.isnan(result.null_statistics.iloc[1, 0])
    assert "deliberate" in result.bootstrap_failures.iloc[0].message


def test_bootstrap_null_moments_and_error_covariance(example, monkeypatch):
    tree, data = example
    draws = []

    def capture(full, reduced, y, lam):
        draws.append(y)
        return 0.0

    monkeypatch.setattr(anova_module, "_fit_pair", capture)
    se = pd.Series(np.linspace(0.1, 0.5, tree.ntips), index=data.index)
    result = tree.pcm.pgls_anova(
        "y ~ x", data, lambda_=0.6, y_stderr=se, nsims=5000, seed=12
    )
    null = result.reduced_fits["x"]
    C = path_covariance(tree) / tree.treenode.height
    C = result.diagnostics.iloc[0].sigma2_null_ml * (
        0.6 * C + 0.4 * np.diag(np.diag(C))
    ) + np.diag(se**2)
    draws = np.array(draws)
    np.testing.assert_allclose(draws.mean(axis=0), null.fittedvalues, atol=0.07)
    np.testing.assert_allclose(np.cov(draws.T), C, atol=0.10)
    assert result.table.iloc[0].method == "bootstrap"


def test_estimated_lambda_is_refit_and_generator_consumed(example, monkeypatch):
    tree, data = example
    original = anova_module._fit_pair
    policies = []

    def wrapped(full, reduced, y, lam):
        policies.append(lam)
        return original(full, reduced, y, lam)

    monkeypatch.setattr(anova_module, "_fit_pair", wrapped)
    rng = np.random.default_rng(1)
    a = tree.pcm.pgls_anova("y ~ x", data, nsims=3, seed=rng)
    b = tree.pcm.pgls_anova("y ~ x", data, nsims=3, seed=rng)
    assert policies == [None] * 6
    assert a.full_fit.lambda_optimized
    assert not np.array_equal(a.null_statistics, b.null_statistics)


def test_stored_r_nlme_marginal_f_and_nested_likelihoods():
    """R nlme-generated fixtures match only explicitly fixed covariance paths."""
    from pathlib import Path

    base = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    trees = pd.read_csv(base / "r_anova_trees.csv").set_index("name").newick
    data = pd.read_csv(base / "r_anova_traits.csv").set_index("tip")
    refs = pd.read_csv(base / "r_anova_values.csv")
    for (name, lam), reference in refs.groupby(["tree", "lambda"]):
        tree = toytree.tree(trees[name])
        result = tree.pcm.pgls_anova("y ~ C(group) + x", data, lambda_=lam)
        for term in ["group", "x"]:
            key = "C(group)" if term == "group" else term
            expected = reference[reference.term == term].set_index("stat").value
            row = result.table.loc[key]
            assert row.statistic == pytest.approx(expected.F, rel=1e-7, abs=1e-9)
            assert row.pvalue == pytest.approx(expected.pvalue, rel=1e-7, abs=1e-9)
            assert row.df == expected.df
            LR = 2 * (
                result.full_fit.log_likelihood - result.reduced_fits[key].log_likelihood
            )
            assert LR == pytest.approx(expected.LR, rel=1e-7, abs=1e-9)


def test_bootstrap_agrees_with_exact_fixed_covariance(example):
    """The LR ordering has the same null tail as the exact nested F statistic."""
    tree, data = example
    exact = tree.pcm.pgls_anova("y ~ x", data, lambda_=0.5)
    boot = tree.pcm.pgls_anova(
        "y ~ x", data, lambda_=0.5, method="bootstrap", nsims=999, seed=918
    )
    assert boot.table.iloc[0].status == "ok"
    prob = exact.table.iloc[0].pvalue
    assert (
        abs(boot.table.iloc[0].pvalue - prob)
        < 4 * np.sqrt(prob * (1 - prob) / 1000) + 0.002
    )


def test_invalid_data_are_rejected(example):
    tree, data = example
    for modified in [
        data.assign(x=np.inf),
        data.assign(y=0.0),
        data.assign(y=1.0),
        data.assign(y=0.4 + 2 * data.x),
        data.assign(
            group=pd.Categorical(data.group, categories=["A", "B", "C", "absent"])
        ),
    ]:
        with pytest.raises((ToytreeError, np.linalg.LinAlgError)):
            tree.pcm.pgls_anova("y ~ C(group) + x", modified, lambda_=1)
    duplicate = data.copy()
    duplicate.index = [data.index[0]] * len(data)
    with pytest.raises(ToytreeError, match="align"):
        tree.pcm.pgls_anova("y ~ x", duplicate, lambda_=1)
    bad_tree = tree.copy()
    bad_tree[0]._dist = -1
    with pytest.raises(ToytreeError, match="nonnegative|non-negative"):
        bad_tree.pcm.pgls_anova("y ~ x", data, lambda_=1)


def test_pgls_search_finds_boundary_mode_beyond_local_optimum():
    """Stored null-bootstrap draw reproduces a missed second likelihood mode."""
    from pathlib import Path

    base = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    tree = toytree.tree(base / "pgls_multimodal.nwk")
    data = pd.read_csv(base / "pgls_multimodal.csv").set_axis(tree.get_tip_labels())
    full = tree.pcm.pgls("y ~ group_B + group_C + x", data)
    null = tree.pcm.pgls("y ~ x", data)
    at_null = tree.pcm.pgls("y ~ group_B + group_C + x", data, lambda_=null.lambda_)
    assert full.log_likelihood >= at_null.log_likelihood - 1e-4
    assert full.log_likelihood >= null.log_likelihood
    assert full.lambda_ > 1


def test_comparison_uses_null_lambda_as_full_model_search_candidate(
    example, monkeypatch
):
    """An inferior initial search gets a real refit at the competing lambda."""
    from dataclasses import replace

    tree, data = example
    original = anova_module.PCMPGLSPruningModel.fit
    calls = []

    def imperfect(model, lambda_=None):
        fit = original(model, lambda_)
        calls.append((model.ncoef, lambda_))
        if lambda_ is None and model.ncoef == 4:
            return replace(fit, lambda_=0.123, log_likelihood=fit.log_likelihood - 100)
        return fit

    monkeypatch.setattr(anova_module.PCMPGLSPruningModel, "fit", imperfect)
    result = tree.pcm.pgls_anova(
        "y ~ C(group) + x", data, reduced_formula="y ~ x", nsims=2, seed=42
    )
    assert result.table.iloc[0].status == "ok"
    assert result.full_fit.lambda_optimized
    assert "comparison-model" in result.full_fit.optimizer_message
    assert any(p == 4 and lam is not None for p, lam in calls)


@pytest.mark.parametrize(
    "newick",
    [
        "((a:1,b:2):1,(c:2,d:1):2,e:3,f:4);",
        "(a:1,b:2,c:3,d:2,e:1,f:4);",
        "((a:0,b:1):1,c:2,d:3,e:1,f:2);",
    ],
)
@pytest.mark.parametrize("lambda_", [0.0, 0.6, 1.0])
def test_batched_pruning_matches_scalar_recursion_and_dense_matrix(newick, lambda_):
    from toytree.pcm.src.regression.pgls import PhyloPruningEngine

    tree = toytree.tree(newick)
    engine = PhyloPruningEngine(tree)
    values = np.random.default_rng(182).normal(size=(6, 4))
    gram, logdet = engine.gram_and_logdet(values, lambda_)
    for i in range(4):
        for j in range(4):
            scalar, scalar_logdet = engine.bilinear_and_logdet(
                values[:, i], values[:, j], lambda_
            )
            assert gram[i, j] == pytest.approx(scalar, rel=1e-11, abs=1e-11)
            assert logdet == pytest.approx(scalar_logdet)
    C = path_covariance(tree)
    C = lambda_ * C + (1 - lambda_) * np.diag(np.diag(C))
    np.testing.assert_allclose(
        gram, values.T @ np.linalg.solve(C, values), rtol=1e-9, atol=1e-9
    )
    assert logdet == pytest.approx(np.linalg.slogdet(C)[1], abs=1e-10)
