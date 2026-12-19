"""Independent likelihood, gradient, alignment, and inference references."""

import importlib
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import block_diag
from scipy.optimize._numdiff import approx_derivative
from scipy.stats import multivariate_normal, t

import toytree
from toytree.pcm.src.regression._pgls_gaussian import dense_profile
from toytree.utils import ToytreeError


def branch_kernel(tree):
    """Construct covariance independently by shared branch incidences."""
    incidence = np.zeros((tree.ntips, tree.nnodes - 1))
    for tip in tree[: tree.ntips]:
        node = tip
        while node.up is not None:
            incidence[tip.idx, node.idx] = np.sqrt(node.dist)
            node = node.up
    covariance = incidence @ incidence.T
    return covariance / np.diag(covariance).max()


def dataset(n=18):
    """Return correlated responses with independently generated errors."""
    tree = toytree.rtree.unittree(n, seed=20)
    rng = np.random.default_rng(29)
    kernel = branch_kernel(tree)
    c = 0.7 * kernel + 0.3 * np.diag(np.diag(kernel))
    sigma = np.array([[0.7, -0.2], [-0.2, 0.4]])
    x = rng.normal(size=n)
    y = (
        np.array([0.4, -0.1])
        + x[:, None] * [0.8, -0.7]
        + rng.multivariate_normal(np.zeros(n * 2), np.kron(c, sigma)).reshape(n, 2)
    )
    data = pd.DataFrame(
        {"x": x, "a": y[:, 0], "b": y[:, 1]}, index=tree.get_tip_labels()
    )
    return tree, data, kernel


def test_independent_gls_likelihood_and_coefficient_covariance():
    """Verify all matrix-normal constants and predictor-major covariance."""
    tree, data, kernel = dataset()
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~ x", data, lambda_=0.7)
    x = np.column_stack((np.ones(len(data)), data.x))
    y = data[["a", "b"]].to_numpy()
    c = 0.7 * kernel + 0.3 * np.diag(np.diag(kernel))
    ci = np.linalg.inv(c)
    inverse = np.linalg.inv(x.T @ ci @ x)
    beta = inverse @ x.T @ ci @ y
    residual = y - x @ beta
    sigma = residual.T @ ci @ residual / len(data)
    np.testing.assert_allclose(fit.params, beta, atol=1e-12)
    np.testing.assert_allclose(fit.sigma, sigma, atol=1e-12)
    expected = multivariate_normal.logpdf(residual.ravel(), cov=np.kron(c, sigma))
    assert fit.log_likelihood == pytest.approx(expected, abs=1e-10)
    np.testing.assert_allclose(
        fit.vcov, np.kron(inverse, sigma) * len(data) / (len(data) - 2)
    )
    assert fit.uncertainty == "exact marginal t"
    interval = fit.conf_int()
    expected = beta.ravel() + t.ppf(0.975, len(data) - 2) * fit.bse.to_numpy().ravel()
    np.testing.assert_allclose(interval.upper, expected)


@pytest.mark.parametrize("lam", [0.0, 0.6, 1.0, None])
def test_scalar_reduction(lam):
    """Reduce to existing PGLS with identical support and units."""
    tree, data, _ = dataset()
    scalar = tree.pcm.pgls("a ~ x", data, lambda_=lam)
    fit = tree.pcm.pgls_multivariate("a", "~ x", data, lambda_=lam)
    np.testing.assert_allclose(fit.params.a, scalar.params, atol=2e-6)
    np.testing.assert_allclose(fit.bse.a, scalar.bse, atol=2e-6)
    assert fit.sigma.iloc[0, 0] == pytest.approx(scalar.sigma2_ml, abs=2e-6)
    assert fit.log_likelihood == pytest.approx(scalar.log_likelihood, abs=2e-6)


def test_dense_error_gradient_and_independent_likelihood():
    """Check ML covariance envelope derivatives with correlated error blocks."""
    tree, data, kernel = dataset(8)
    x = np.column_stack((np.ones(8), data.x))
    y = data[["a", "b"]].to_numpy()
    error = np.array([[[0.1 + i / 80, 0.03], [0.03, 0.2]] for i in range(8)])
    params = np.array([0.9, 0.2, 0.7, 0.65])

    def unpack(values):
        factor = np.array([[values[0], 0], [values[1], values[2]]])
        return factor, factor @ factor.T

    factor, sigma = unpack(params)
    fitted, gradient, dlam = dense_profile(y, x, kernel, error, sigma, params[-1], True)
    expected_gradient = np.r_[
        ((gradient + gradient.T) @ factor)[np.tril_indices(2)], dlam
    ]

    def objective(values):
        _, covariance = unpack(values)
        return -dense_profile(y, x, kernel, error, covariance, values[-1])[
            "log_likelihood"
        ]

    np.testing.assert_allclose(
        expected_gradient,
        approx_derivative(objective, params).ravel(),
        atol=1e-6,
        rtol=1e-6,
    )
    c = params[-1] * kernel + (1 - params[-1]) * np.diag(np.diag(kernel))
    total = np.kron(c, sigma) + block_diag(*error)
    design = np.kron(x, np.eye(2))
    precision = np.linalg.inv(total)
    vcov = np.linalg.inv(design.T @ precision @ design)
    beta = vcov @ design.T @ precision @ y.ravel()
    np.testing.assert_allclose(fitted["beta"].ravel(), beta, atol=1e-11)
    np.testing.assert_allclose(fitted["vcov"], vcov, atol=1e-11)
    assert fitted["log_likelihood"] == pytest.approx(
        multivariate_normal.logpdf(y.ravel(), mean=design @ beta, cov=total),
        abs=1e-10,
    )


def test_fitted_error_likelihood_scalar_and_zero_boundary():
    """Match scalar error fitting and include an absent process boundary."""
    tree, data, _ = dataset(12)
    errors = {tip: np.array([[0.04]]) for tip in tree.get_tip_labels()}
    fit = tree.pcm.pgls_multivariate("a", "~x", data, lambda_=0.6, error_cov=errors)
    scalar = tree.pcm.pgls(
        "a~x", data, lambda_=0.6, y_stderr=pd.Series(0.2, index=data.index)
    )
    assert fit.converged
    np.testing.assert_allclose(fit.params.a, scalar.params, atol=1e-6)
    assert fit.log_likelihood == pytest.approx(scalar.log_likelihood, abs=1e-6)
    data["a"] = 1 + 2 * data.x
    boundary = tree.pcm.pgls_multivariate("a", "~x", data, error_cov=errors)
    assert boundary.converged
    assert boundary.sigma.iloc[0, 0] < 1e-12
    assert boundary.diagnostics["process_boundary"]
    assert not boundary.diagnostics["lambda_structurally_active"]


def test_correlated_error_alignment_and_units():
    """Align both covariance axes and retain absolute response units."""
    tree, data, _ = dataset(12)
    errors = {
        tip: pd.DataFrame(
            [[0.05, 0.02], [0.02, 0.08]], index=["a", "b"], columns=["a", "b"]
        )
        for tip in data.index
    }
    fit = tree.pcm.pgls_multivariate(
        ["a", "b"], "~x", data, lambda_=0.5, error_cov=errors
    )
    shuffled = {tip: value.loc[["b", "a"], ["b", "a"]] for tip, value in errors.items()}
    other = tree.pcm.pgls_multivariate(
        ["a", "b"], "~x", data.iloc[::-1], lambda_=0.5, error_cov=shuffled
    )
    pd.testing.assert_frame_equal(fit.params, other.params)
    assert fit.converged
    assert fit.uncertainty == "conditional normal approximation"
    assert fit.diagnostics["observation_order"] == "tip-major"


def test_tree_rescaling_response_order_and_no_mutation():
    """Row, trait, and branch-unit changes preserve the same model."""
    tree, data, _ = dataset()
    original = tree.write()
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~x", data, lambda_=0.6)
    other = tree.mod.edges_scale_to_root_height(30).pcm.pgls_multivariate(
        ["b", "a"],
        "~x",
        data.iloc[::-1],
        lambda_=0.6,
    )
    np.testing.assert_allclose(fit.params, other.params[["a", "b"]], atol=1e-10)
    assert fit.log_likelihood == pytest.approx(other.log_likelihood)
    assert tree.write() == original
    assert other.normalization_height == pytest.approx(30)


def test_nonultrametric_polytomy_and_zero_branches():
    """Exact covariance without jitter works whenever the model is nonsingular."""
    tree = toytree.tree("((a:1,b:2,c:3):0,d:4,e:2,f:3);")
    rng = np.random.default_rng(12)
    data = pd.DataFrame(
        rng.normal(size=(6, 3)), columns=["x", "a", "b"], index=tree.get_tip_labels()
    )
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~x", data, lambda_=1)
    assert fit.converged
    assert fit.normalization_height == 4


@pytest.mark.parametrize(
    "change,match",
    [
        (lambda d: d.assign(a=np.nan), "finite"),
        (lambda d: d.assign(x=np.nan), "incomplete"),
        (lambda d: d.assign(a="red"), "continuous"),
        (lambda d: d.assign(a=True), "continuous"),
        (lambda d: d.assign(a=1j), "continuous"),
    ],
)
def test_invalid_data(change, match):
    """Reject unsupported observations instead of dropping or coercing them."""
    tree, data, _ = dataset()
    with pytest.raises(ToytreeError, match=match):
        tree.pcm.pgls_multivariate(["a", "b"], "~x", change(data))


def test_invalid_contracts():
    """Reject missing error, ambiguous formulas, singular designs and controls."""
    tree, data, _ = dataset()
    for kwargs in (
        {"lambda_": True},
        {"lambda_bounds": (-1, 1)},
        {"lambda_": 1.1},
        {"max_iter": False},
        {"nstarts": 0},
    ):
        with pytest.raises(ToytreeError):
            tree.pcm.pgls_multivariate(["a", "b"], "~x", data, **kwargs)
    with pytest.raises(ToytreeError, match="RHS-only"):
        tree.pcm.pgls_multivariate(["a", "b"], "a~x", data)
    with pytest.raises(ToytreeError, match="unique"):
        tree.pcm.pgls_multivariate(["a", "a"], "~x", data)
    with pytest.raises(ToytreeError, match="rank deficient"):
        tree.pcm.pgls_multivariate(["a", "b"], "~x + same", data.assign(same=data.x))
    with pytest.raises(ToytreeError, match="exactly one"):
        tree.pcm.pgls_multivariate(["a", "b"], "~x", data, error_cov={})
    errors = {tip: np.array([[1, 2], [2, 1]]) for tip in data.index}
    with pytest.raises(ToytreeError, match="positive semidefinite"):
        tree.pcm.pgls_multivariate(["a", "b"], "~x", data, error_cov=errors)
    with pytest.raises(ToytreeError, match="singular"):
        tree.pcm.pgls_multivariate(["a", "b"], "~x", data.assign(b=data.a), lambda_=0.5)
    with pytest.raises(ToytreeError, match="singular"):
        tree.pcm.pgls_multivariate(
            "a", "~x", data.assign(a=1 + 2 * data.x), lambda_=0.5
        )


def test_joint_bootstrap_replay_and_failure_retention(monkeypatch):
    """Test the full null/alternative workflow and preserve every failed draw."""
    tree, data, _ = dataset(12)
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~x", data, lambda_=0.6)
    a = fit.test_terms("x", nrep=15, seed=51)
    b = fit.test_terms("x", nrep=15, seed=51)
    assert a.complete and 0 < a.pvalue <= 1
    assert a.pvalue == (1 + (a.replicates.statistic >= a.statistic).sum()) / 16
    pd.testing.assert_frame_equal(a.replicates, b.replicates)
    module = importlib.import_module("toytree.pcm.src.regression.pgls_multivariate")
    original = module._fit
    calls = [0]

    def failed(*args, **kwargs):
        calls[0] += 1
        if calls[0] > 1:
            raise ToytreeError("deliberate bootstrap failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "_fit", failed)
    failed_test = fit.test_terms("x", nrep=4, seed=51)
    assert not failed_test.complete and failed_test.pvalue is None
    assert len(failed_test.replicates) == 4
    assert failed_test.replicates.error.str.contains("deliberate").all()


def test_estimated_lambda_uncertainty_and_bootstrap_refits():
    """Free covariance is not presented as exact finite-sample inference."""
    tree, data, _ = dataset(12)
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~x", data)
    assert fit.converged and fit.lambda_optimized
    assert fit.uncertainty == "conditional normal approximation"
    test = fit.test_terms("x", nrep=4, seed=22)
    assert test.complete
    assert test.replicates.alt_lambda.nunique() > 1


def test_optional_import_isolation():
    """Using the new Gaussian fitter never imports the optional NUTS stack."""
    subprocess.run(
        [
            sys.executable,
            "-c",
            "import sys, toytree; "
            "f = toytree.pcm.pgls_multivariate; "
            "assert 'torch' not in sys.modules and 'pyro' not in sys.modules",
        ],
        check=True,
    )


def test_base_r_fixed_kernel_reference(tmp_path):
    """Compare a matched likelihood and coefficients to independent base R."""
    rscript = shutil.which("Rscript")
    if rscript is None:
        pytest.skip("Optional base R reference is unavailable.")
    tree, data, kernel = dataset()
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~x", data, lambda_=0.7)
    matrices = [
        np.column_stack((np.ones(len(data)), data.x)),
        data[["a", "b"]].to_numpy(),
        0.7 * kernel + 0.3 * np.diag(np.diag(kernel)),
    ]
    paths = []
    for name, matrix in zip(["x", "y", "c"], matrices):
        path = tmp_path / f"{name}.csv"
        pd.DataFrame(matrix).to_csv(path, index=False)
        paths.append(str(path))
    reference = (
        Path(__file__).resolve().parents[2]
        / "validation/pcm_inference/pgls_extensions/reference.R"
    )
    output = subprocess.check_output([rscript, str(reference), *paths], text=True)
    expected = np.fromstring(output, sep="\n")
    observed = np.r_[
        fit.params.to_numpy().ravel(order="F"),
        fit.sigma.to_numpy().ravel(order="F"),
        fit.log_likelihood,
    ]
    np.testing.assert_allclose(observed, expected, atol=1e-10, rtol=1e-10)


def test_simulator_labels_replay_and_deterministic_mean():
    """Simulator honors labeled coefficients, zero variance and RNG state."""
    tree, data, _ = dataset(12)
    coefficients = pd.DataFrame(
        [[0.8, -0.5], [0.2, -0.1]], index=["x", "Intercept"], columns=["a", "b"]
    )
    sigma = pd.DataFrame(
        [[0.4, -0.2], [-0.2, 0.7]], index=["b", "a"], columns=["b", "a"]
    )
    a = tree.pcm.simulate_pgls_multivariate(
        "~x", coefficients, sigma, data[["x"]], seed=8
    )
    b = tree.pcm.simulate_pgls_multivariate(
        "~x", coefficients, sigma, data[["x"]].iloc[::-1], seed=8
    )
    pd.testing.assert_frame_equal(a, b)
    mean = tree.pcm.simulate_pgls_multivariate(
        "~x", coefficients, np.zeros((2, 2)), data[["x"]], seed=8
    )
    np.testing.assert_allclose(
        mean, [0.2, -0.1] + data.x.to_numpy()[:, None] * [0.8, -0.5]
    )
    rng = np.random.default_rng(8)
    first = tree.pcm.simulate_pgls_multivariate(
        "~x", coefficients, sigma, data[["x"]], seed=rng
    )
    second = tree.pcm.simulate_pgls_multivariate(
        "~x", coefficients, sigma, data[["x"]], seed=rng
    )
    assert not first.equals(second)


def test_simulator_joint_covariance():
    """Empirical joint moments match independently built Gaussian covariance."""
    tree = toytree.tree("((a:1,b:1):1,c:2,d:2);")
    coefficients = pd.DataFrame([[0.2, -0.1]], index=["Intercept"], columns=["a", "b"])
    sigma = np.array([[0.7, -0.2], [-0.2, 0.4]])
    error = {tip: np.eye(2) * 0.1 for tip in tree.get_tip_labels()}
    rng = np.random.default_rng(992)
    draws = np.array(
        [
            tree.pcm.simulate_pgls_multivariate(
                "~1",
                coefficients,
                sigma,
                error_cov=error,
                lambda_=0.6,
                seed=rng,
            )
            .to_numpy()
            .ravel()
            for _ in range(2000)
        ]
    )
    kernel = branch_kernel(tree)
    c = 0.6 * kernel + 0.4 * np.diag(np.diag(kernel))
    expected = np.kron(c, sigma) + np.eye(8) * 0.1
    np.testing.assert_allclose(draws.mean(axis=0), np.tile([0.2, -0.1], 4), atol=0.08)
    np.testing.assert_allclose(np.cov(draws.T), expected, atol=0.07)


def test_flower_example_sampling_and_mechanisms():
    """Teaching mechanisms preserve independent assay identities and truth."""
    from toytree.pcm.examples.flower_pigments import simulate_flower_pigments

    first = simulate_flower_pigments(seed=81031)
    other = simulate_flower_pigments(seed=81031)
    pd.testing.assert_frame_equal(first.population, other.population)
    pd.testing.assert_frame_equal(first.rna, other.rna)
    assert len(first.truth["shifts"]) == 6
    assert first.rna.groupby(["species", "tissue"]).size().eq(3).all()
    assert first.chemistry.groupby("species").size().eq(3).all()
    assert set(first.rna.plant).isdisjoint(first.chemistry.plant)
    assert set(first.images.plant).isdisjoint(first.chemistry.plant)
    for name, expected in [
        ("shared", [0.9, 0.8]),
        ("null", [0, 0]),
        ("threshold", [1.8, -1.6]),
    ]:
        example = simulate_flower_pigments(name, seed=81031)
        np.testing.assert_allclose(
            example.truth["module_coefficients"].loc["driver"], expected
        )


def test_star_kernel_identifiability_and_optimizer_failures(monkeypatch):
    """Flat lambda profiles and failed searches remain distinguishable."""
    tree = toytree.tree("(a:1,b:1,c:1,d:1,e:1,f:1,g:1,h:1);")
    rng = np.random.default_rng(44)
    data = pd.DataFrame(
        rng.normal(size=(8, 3)), index=tree.get_tip_labels(), columns=["x", "a", "b"]
    )
    fit = tree.pcm.pgls_multivariate(["a", "b"], "~x", data)
    assert fit.converged
    assert not fit.diagnostics["lambda_structurally_active"]
    assert not (fit.optimizer_records.kind == "optimizer").any()
    tree, data, _ = dataset(16)
    module = importlib.import_module("toytree.pcm.src.regression.pgls_multivariate")
    profile = module.separable_profile

    def interior_profile(y, x, kernel, value):
        result = profile(y, x, kernel, value)
        # Force a bracketed optimum independently of random-draw decompositions
        # across NumPy/LAPACK versions; the real optimizer still exhausts its budget.
        result["log_likelihood"] = -(value - 0.6) ** 2
        return result

    monkeypatch.setattr(module, "separable_profile", interior_profile)
    failed = tree.pcm.pgls_multivariate(["a", "b"], "~x", data, max_iter=1)
    assert not failed.converged
    searches = failed.optimizer_records.query("kind == 'optimizer'")
    assert len(searches) and not searches.success.any()
    with pytest.raises(ToytreeError, match="converged"):
        failed.test_terms("x", nrep=3)
