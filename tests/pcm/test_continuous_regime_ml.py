"""Independent Gaussian references and contracts for supplied-regime inference."""

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize
from scipy.stats import multivariate_normal

import toytree
from toytree.pcm.src.continuous.fit_continuous_regime_ml import RegimeGaussianModel
from toytree.utils import ToytreeError


@pytest.fixture
def example():
    """Supply a non-ultrametric tree with repeated edge regimes."""
    tree = toytree.tree("((a:.2,b:.4):.5,(c:.3,d:.7):.2,e:1.1,f:.8);")
    regime = pd.Series(["A", "B", "A", "B", "A", "B", "A", "B", "A"])
    data = pd.Series([0.1, -0.3, 1.2, 0.7, -0.4, 1.4], name="X")
    return tree, data, regime


def dense_reference(tree, regime, rates, alpha, optima, root):
    """Solve the complete linear structural equations, independently of paths."""
    n = tree.nnodes
    equations, variance, forcing = np.eye(n), np.zeros(n), np.zeros(n)
    forcing[-1] = root
    for node in tree[:-1]:
        label, t = regime[node.idx], node.dist
        a = np.exp(-alpha * t)
        equations[node.idx, node.up.idx] = -a
        variance[node.idx] = rates[label] * (
            t if alpha == 0 else (1 - a * a) / (2 * alpha)
        )
        forcing[node.idx] = (1 - a) * optima[label]
    transfer = np.linalg.inv(equations)
    return transfer @ forcing, transfer @ np.diag(variance) @ transfer.T


@pytest.mark.parametrize("alpha", [0.0, 1e-7, 0.7, 5.0])
@pytest.mark.parametrize("root", [None, -0.2])
def test_fixed_parameters_dense_profile_and_conditioning(example, alpha, root):
    """Compare profile coefficients and moments with structural equations."""
    tree, y, regime = example
    error = pd.Series(np.linspace(0.05, 0.2, tree.ntips))
    model = RegimeGaussianModel(tree, y, regime, "OU", None, root, error, (0.0, 8.0))
    rates = dict(A=0.8, B=0.8)
    fit = model.evaluate([0.8, 0.8], alpha)
    zero = dict(A=0.0, B=0.0)
    offset, cov = dense_reference(tree, regime, rates, alpha, zero, root or 0.0)
    columns = []
    for label in model.labels:
        opt = {k: float(k == label) for k in model.labels}
        m, _ = dense_reference(
            tree,
            regime,
            rates,
            alpha,
            opt,
            opt[regime.iloc[-1]] if root is None else root,
        )
        columns.append(m - offset)
    design = np.column_stack(columns)
    C = cov[: tree.ntips, : tree.ntips] + np.diag(error**2)
    active = np.any(design[: tree.ntips] != 0, axis=0)
    x = design[: tree.ntips, active]
    beta = np.linalg.solve(
        x.T @ np.linalg.solve(C, x), x.T @ np.linalg.solve(C, y - offset[: tree.ntips])
    )
    np.testing.assert_allclose(fit["coefficient"][active], beta, rtol=1e-7, atol=1e-8)
    assert fit["log_likelihood"] == pytest.approx(
        multivariate_normal.logpdf(y, mean=offset[: tree.ntips] + x @ beta, cov=C),
        abs=1e-8,
    )
    actual_cov, actual_design, actual_offset = model.moments(
        [0.8, 0.8], alpha, range(tree.nnodes)
    )
    np.testing.assert_allclose(actual_cov, cov, atol=1e-9)
    np.testing.assert_allclose(actual_design, design, atol=1e-12)
    np.testing.assert_allclose(actual_offset, offset, atol=1e-12)


@pytest.mark.parametrize("process", ["BM", "OU"])
def test_single_regime_reduces_to_established_fit(example, process):
    """Match the current BM/OU likelihood and ancestral conditioning."""
    tree, y, regime = example
    regime[:] = "A"
    new = tree.pcm.infer_ancestral_states_continuous_regime_ml(
        y, regime, process, bounds_alpha=(0.0, 5.0), nstarts=2, seed=12
    )
    old = tree.pcm.infer_ancestral_states_continuous_ml(
        y, process, bounds_alpha=(0.0, 5.0)
    )
    assert new["model_fit"].log_likelihood == pytest.approx(
        old["model_fit"].log_likelihood, abs=1e-6
    )
    np.testing.assert_allclose(new["data"], old["data"], atol=1e-5)


def test_bms_optimized_likelihood_matches_independent_dense_search(example):
    """Compare independent parameterization, covariance and optimizer."""
    tree, y, regime = example
    error = pd.Series(np.linspace(0.1, 0.3, tree.ntips))
    result = tree.pcm.fit_continuous_regime_ml(
        y, regime, y_stderr=error, nstarts=2, seed=3
    )

    def objective(logrates):
        _, C = dense_reference(
            tree,
            regime,
            dict(zip(["A", "B"], np.exp(logrates))),
            0.0,
            dict(A=0.0, B=0.0),
            0.0,
        )
        C = C[: tree.ntips, : tree.ntips] + np.diag(error**2)
        ones = np.ones(tree.ntips)
        mu = (ones @ np.linalg.solve(C, y)) / (ones @ np.linalg.solve(C, ones))
        return -multivariate_normal.logpdf(y, mean=ones * mu, cov=C)

    independent = minimize(
        objective,
        np.zeros(2),
        method="Nelder-Mead",
        options=dict(xatol=1e-10, fatol=1e-10),
    )
    assert result.log_likelihood == pytest.approx(-independent.fun, abs=1e-6)
    np.testing.assert_allclose(
        result.parameter_table.sigma2, np.exp(independent.x), rtol=1e-4, atol=1e-7
    )


@pytest.mark.parametrize("process", ["BM", "OU"])
def test_noisy_ancestral_conditioning_and_reuse(example, process):
    """Check full dense conditioning and fingerprint-protected fit reuse."""
    tree, y, regime = example
    error = pd.Series(np.linspace(0.1, 0.3, tree.ntips))
    kwargs = dict(model=process, root_state=-0.2, y_stderr=error, nstarts=2, seed=4)
    rec = tree.pcm.infer_ancestral_states_continuous_regime_ml(y, regime, **kwargs)
    fit = rec["model_fit"]
    alpha = fit.parameter_table.alpha.iloc[0] if process == "OU" else 0.0
    opt = fit.simulation_optimum or dict.fromkeys(fit.regime_labels, 0.0)
    mean, C = dense_reference(
        tree, regime, fit.parameter_table.sigma2.to_dict(), alpha, opt, -0.2
    )
    obs = C[: tree.ntips, : tree.ntips] + np.diag(error**2)
    expected = mean + C[:, : tree.ntips] @ np.linalg.solve(obs, y - mean[: tree.ntips])
    variance = np.diag(C - C[:, : tree.ntips] @ np.linalg.solve(obs, C[: tree.ntips]))
    np.testing.assert_allclose(rec["data"].X_anc, expected, atol=1e-9)
    np.testing.assert_allclose(rec["data"].X_anc_var, variance, atol=1e-9)
    assert (rec["data"].X_anc_var.iloc[: tree.ntips] > 0).all()
    assert rec["data"].X_anc_var.iloc[-1] == 0.0
    replay = tree.pcm.infer_ancestral_states_continuous_regime_ml(
        y.iloc[::-1],
        regime.iloc[::-1],
        shared=fit.shared,
        y_stderr=error,
        model_fit=fit,
    )
    pd.testing.assert_frame_equal(rec["data"], replay["data"])
    assert "X_anc" not in tree.features
    with pytest.raises(ToytreeError, match="do not match"):
        tree.pcm.infer_ancestral_states_continuous_regime_ml(
            y + 0.1, regime, y_stderr=error, model_fit=fit
        )
    with pytest.raises(ToytreeError, match="do not match"):
        tree.pcm.infer_ancestral_states_continuous_regime_ml(y, regime, model_fit=fit)


def test_missing_root_regime_allowed_for_bm_and_fixed_root_ou(example):
    """Require root labels only when they determine the OU mean."""
    tree, y, regime = example
    regime.iloc[-1] = pd.NA
    for model in ["BM", "OU"]:
        fit = tree.pcm.fit_continuous_regime_ml(
            y, regime, model, root_state=0.0, nstarts=1
        )
        assert np.isfinite(fit.log_likelihood)
    with pytest.raises(ToytreeError, match="root regime"):
        tree.pcm.fit_continuous_regime_ml(y, regime, "OU")


def test_constant_trait_fixed_root_has_finite_bm_ml(example):
    """Different known root and constant tips still identify positive diffusion."""
    tree, y, regime = example
    y[:] = 1.0
    fit = tree.pcm.fit_continuous_regime_ml(
        y, regime, shared=["sigma2"], root_state=0.0
    )
    assert np.isfinite(fit.log_likelihood) and fit.parameter_table.sigma2.min() > 0
    with pytest.raises(ToytreeError, match="Constant"):
        tree.pcm.fit_continuous_regime_ml(y, regime)


@pytest.mark.parametrize(
    "kwargs,match",
    [
        ({"nstarts": 0}, "nstarts"),
        ({"max_iter": True}, "max_iter"),
        ({"bounds_alpha": (2, 1)}, "bounds_alpha"),
        ({"bounds_alpha": (-1, 2)}, "bounds_alpha"),
        ({"root_state": np.inf}, "root_state"),
        ({"model": "EB"}, "model"),
        ({"shared": "sigma2"}, "sequence"),
        ({"shared": ["alpha"]}, "supports"),
        ({"shared": ["sigma2", "sigma2"]}, "unique"),
        ({"y_stderr": [-1] * 6}, "identity"),
    ],
)
def test_invalid_controls(example, kwargs, match):
    """Reject invalid or unsupported numerical and sharing controls."""
    tree, y, regime = example
    with pytest.raises(ToytreeError, match=match):
        tree.pcm.fit_continuous_regime_ml(y, regime, **kwargs)


@pytest.mark.parametrize(
    "case,match",
    [
        ("missing", "missing"),
        ("duplicate", "unique"),
        ("alias", "same node"),
        ("internal", "tip-only"),
        ("regime", "Every non-root"),
    ],
)
def test_identity_and_observation_validation(example, case, match):
    """Reject missing, duplicate and unsupported internal observations."""
    tree, y, regime = example
    if case == "missing":
        y.iloc[0] = np.nan
    if case == "duplicate":
        y.index = [0, 0, 2, 3, 4, 5]
    if case == "alias":
        y.loc["a"] = 0.2
    if case == "internal":
        y.loc[6] = 0.2
    if case == "regime":
        regime.iloc[6] = np.nan
    with pytest.raises(ToytreeError, match=match):
        tree.pcm.fit_continuous_regime_ml(y, regime)


def test_zero_edges_singular_covariance_and_regime_rate_rank():
    """Reject singular covariance and observationally identical rate patterns."""
    tree = toytree.tree("((a:.5):.5,(b:.5):.5,(c:.5):.5);")
    y = pd.Series([0.1, -0.3, 0.6])
    regime = pd.Series(["A", "A", "A", "B", "B", "B", "A"])
    with pytest.raises(ToytreeError, match="covariance design is rank deficient"):
        tree.pcm.fit_continuous_regime_ml(y, regime)
    tree = toytree.tree("((a:0,b:0):.5,c:1);")
    regime = pd.Series("A", index=range(tree.nnodes))
    with pytest.raises(ToytreeError, match="Singular"):
        tree.pcm.fit_continuous_regime_ml(y, regime)
    fit = tree.pcm.fit_continuous_regime_ml(
        y, regime, y_stderr=pd.Series([0.1] * 3), nstarts=1
    )
    assert np.isfinite(fit.log_likelihood)


@pytest.mark.parametrize("process", ["BM", "OU"])
def test_time_units_reordering_and_lowercase_reconstruction(example, process):
    """Preserve likelihood and conditioning under branch-unit changes."""
    tree, y, regime = example
    rec = tree.pcm.infer_ancestral_states_continuous_regime_ml(
        y, regime, process.lower(), nstarts=1, seed=7, bounds_alpha=(0.0, 4.0)
    )
    scaled = tree.copy()
    for node in scaled[:-1]:
        node._dist *= 10
    scaled._update()
    other = scaled.pcm.infer_ancestral_states_continuous_regime_ml(
        y.iloc[::-1],
        regime.iloc[::-1],
        process,
        nstarts=1,
        seed=7,
        bounds_alpha=(0.0, 0.4),
    )
    assert rec["model_fit"].log_likelihood == pytest.approx(
        other["model_fit"].log_likelihood, abs=1e-6
    )
    np.testing.assert_allclose(rec["data"], other["data"], atol=1e-5)
    np.testing.assert_allclose(
        rec["model_fit"].parameter_table.sigma2,
        other["model_fit"].parameter_table.sigma2 * 10,
        rtol=1e-5,
        atol=1e-6,
    )


def test_endpoint_candidates_and_unidentified_boundary_optima(example):
    """Evaluate alpha endpoints explicitly and retain inactive means at zero."""
    tree, y, regime = example
    model = RegimeGaussianModel(tree, y, regime, "OU", None, None, None, (0.0, 3.0))
    fit = model.evaluate([1.0, 1.0], alpha=0.0, profile_scale=True)
    assert fit["rank"] == 1
    assert not fit["active"][1]
    result = tree.pcm.fit_continuous_regime_ml(
        y, regime, "OU", nstarts=1, bounds_alpha=(0.0, 3.0)
    )
    starts = result.optimizer_starts.set_index("start")
    assert np.isfinite(starts.loc["alpha=0", "log_likelihood"])
    assert np.isfinite(starts.loc["alpha=3", "log_likelihood"])
    assert result.log_likelihood >= starts.log_likelihood.max() - 1e-12


def test_zero_diffusion_boundary_with_observation_error(example):
    """A zero process variance is a valid density when errors supply variance."""
    tree, y, regime = example
    y[:] = 0.0
    result = tree.pcm.infer_ancestral_states_continuous_regime_ml(
        y,
        regime,
        shared=["sigma2"],
        root_state=0.0,
        y_stderr=pd.Series(0.2, index=y.index),
        nstarts=1,
    )
    fit = result["model_fit"]
    assert fit.boundary and (fit.parameter_table.sigma2 == 0).all()
    np.testing.assert_array_equal(result["data"], 0.0)
    assert fit.log_likelihood == pytest.approx(
        multivariate_normal.logpdf(y, cov=np.eye(len(y)) * 0.04)
    )


def test_tip_only_covariance_during_fitting(example, monkeypatch):
    """Fitting never allocates the all-node covariance needed by reconstruction."""
    from toytree.pcm.src.continuous._gaussian_tree import ScalarGaussianTree

    tree, y, regime = example
    original = ScalarGaussianTree.covariance
    calls = []

    def tracked(self, attenuation, innovation, indices):
        calls.append(len(indices))
        return original(self, attenuation, innovation, indices)

    monkeypatch.setattr(ScalarGaussianTree, "covariance", tracked)
    tree.pcm.fit_continuous_regime_ml(y, regime, "OU", nstarts=1)
    assert calls and set(calls) == {tree.ntips}


def test_ou_mean_rank_failure_has_actionable_diagnostic():
    """Equal regime histories at every tip cannot identify different optima."""
    tree = toytree.tree("((a:.5):.5,(b:.5):.5,(c:.5):.5);")
    regime = pd.Series(["A", "A", "A", "B", "B", "B", "A"])
    with pytest.raises(ToytreeError, match="rank deficient"):
        tree.pcm.fit_continuous_regime_ml(pd.Series([0.1, -0.3, 0.6]), regime, "OU")


def test_regime_simulator_matches_independent_gaussian_moments(example):
    """The existing generator pairs with the same edge units and fixed root."""
    tree, _, regime = example
    rates, optima, alpha, root = dict(A=0.5, B=1.2), dict(A=-0.4, B=0.9), 0.7, 0.2
    mean, covariance = dense_reference(tree, regime, rates, alpha, optima, root)
    rng = np.random.default_rng(404)
    draws = np.array(
        [
            tree.pcm.simulate_continuous_trait(
                model="OU",
                params={k: (v, alpha) for k, v in rates.items()},
                regime=regime,
                optimum=optima,
                root_state=root,
                seed=rng,
            ).to_numpy()
            for _ in range(1200)
        ]
    )
    np.testing.assert_allclose(draws.mean(axis=0), mean, atol=0.075)
    np.testing.assert_allclose(np.cov(draws.T), covariance, atol=0.08)


def test_matched_ouwie_profiled_likelihoods_and_means():
    """Compare OU exactly and BM within OUwie's 1e-10-alpha approximation."""
    from pathlib import Path

    path = (
        Path(__file__).resolve().parents[2]
        / "validation/pcm_inference/fixtures/r_regime_cases.csv"
    )
    cases = pd.read_csv(path)
    assert len(cases) == 48
    for case in cases.itertuples():
        tree = toytree.tree(case.newick, internal_labels="name")
        for node in tree[:-1]:
            node._dist *= case.units
        tree._update()
        regime = pd.Series({n.idx: int(n.name) for n in tree[tree.ntips :]})
        regime = pd.concat([pd.Series([1, 2, 1, 2, 1, 2]), regime]).sort_index()
        y = pd.Series([0.1, -0.3, 1.2, 0.7, -0.4, 1.4])
        error = pd.Series(np.linspace(0.05, 0.2, 6)) if case.error else None
        model = RegimeGaussianModel(
            tree, y, regime, case.process, None, None, error, (0.0, 20.0)
        )
        fit = model.evaluate([case.sigma2_1, case.sigma2_2], case.alpha)
        tolerance = 1e-5 if case.process == "BM" else 1e-9
        assert fit["log_likelihood"] == pytest.approx(
            case.log_likelihood, abs=tolerance
        ), case.case
        expected = [case.mean_1] if case.process == "BM" else [case.mean_1, case.mean_2]
        np.testing.assert_allclose(
            fit["coefficient"], expected, atol=tolerance, rtol=0, err_msg=case.case
        )


def test_singular_diffusion_faces_are_rejected_without_optimization(example):
    """A structurally impossible boundary must not consume an optimizer budget."""
    tree, y, regime = example
    fit = tree.pcm.fit_continuous_regime_ml(y, regime, nstarts=1, seed=3)
    faces = fit.optimizer_starts.iloc[-2:]
    assert (faces.nfev == 1).all()
    assert not faces.converged.any()
    assert np.isneginf(faces.log_likelihood).all()
