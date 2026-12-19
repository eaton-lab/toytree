"""Independent references for experimental shape and latent-state inference."""

import copy
from itertools import product

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import multivariate_normal, norm

import toytree
from toytree.pcm.src.regression._pgls_nonlinear_sampler import (
    LatentCurveSampler,
    normal_interval_logmass,
)
from toytree.pcm.src.regression.pgls_curve import (
    _sur_beta,
    compare_pgls_shapes,
    curve_values,
    sur_profile,
)


def fixed_example():
    """Return deterministic two-response data with different generating cutoffs."""
    tree = toytree.rtree.unittree(14, seed=407)
    rng = np.random.default_rng(408)
    x = np.linspace(-2, 2, 14)
    frame = pd.DataFrame(
        dict(
            x=x,
            a=1.2 * (x > -0.4) + rng.normal(0, 0.3, 14),
            b=-0.9 * (x > 0.4) + rng.normal(0, 0.3, 14),
        ),
        index=tree.get_tip_labels(),
    )
    return tree, frame


def test_response_specific_gls_against_dense():
    """Verify SUR coefficients and likelihood against independent dense calculations."""
    rng = np.random.default_rng(415)
    n, q, p = 17, 2, 3
    x = rng.normal(size=(n, q, p))
    x[:, :, 0] = 1
    y = rng.normal(size=(n, q))
    sigma = np.array([[1.0, 0.65], [0.65, 1.7]])
    D = np.zeros((n * q, p * q))
    for i, j, k in product(range(n), range(q), range(p)):
        D[i * q + j, k * q + j] = x[i, j, k]
    V = np.kron(np.eye(n), sigma)
    ref = np.linalg.solve(
        D.T @ np.linalg.solve(V, D), D.T @ np.linalg.solve(V, y.ravel())
    )
    np.testing.assert_allclose(_sur_beta(x, y, sigma).ravel(), ref, atol=1e-12)
    fit = sur_profile(y, x, np.eye(n))
    error = y.ravel() - D @ fit["beta"].ravel()
    assert fit["log_likelihood"] == pytest.approx(
        multivariate_normal.logpdf(error, cov=np.kron(np.eye(n), fit["sigma"]))
    )

    def objective(beta):
        e = y - np.einsum("njp,pj->nj", x, beta.reshape(p, q))
        return 0.5 * n * np.linalg.slogdet(e.T @ e / n)[1]

    alternative = minimize(
        objective, np.zeros(p * q), method="BFGS", options={"gtol": 1e-9}
    )
    np.testing.assert_allclose(fit["beta"].ravel(), alternative.x, atol=2e-5)


def test_exhaustive_pairs_and_shared_reduction():
    """Enumerate admissible partitions independently and verify shared reductions."""
    tree, data = fixed_example()
    fit = tree.pcm.pgls_threshold(
        ["a", "b"], "x", data=data, lambda_=0.4, cutoffs="response_specific"
    )
    shared = tree.pcm.pgls_threshold(["a", "b"], "x", data=data, lambda_=0.4)
    assert len(fit.profile) == len(shared.profile) ** 2
    assert fit.complete
    C = 0.4 * fit._data.kernel + 0.6 * np.diag(fit._data.kernel.diagonal())
    L = np.linalg.cholesky(C)
    y = np.linalg.solve(L, data[["a", "b"]])
    scores = []
    for indices in product(range(5, 10), repeat=2):
        X = np.stack(
            [
                np.linalg.solve(L, np.column_stack([np.ones(14), np.arange(14) >= i]))
                for i in indices
            ],
            axis=1,
        )

        def objective(b):
            e = y - np.einsum("njp,pj->nj", X, b.reshape(2, 2))
            return 0.5 * 14 * np.linalg.slogdet(e.T @ e / 14)[1]

        start = np.column_stack(
            [np.linalg.lstsq(X[:, j], y[:, j], rcond=None)[0] for j in range(2)]
        )
        ref = minimize(objective, start.ravel(), method="BFGS", options={"gtol": 1e-8})
        scores.append(
            -ref.fun - 14 * np.log(2 * np.pi) - 14 - 2 * np.log(L.diagonal()).sum()
        )
    np.testing.assert_allclose(fit.profile.log_likelihood, scores, atol=1e-6)
    diagonal = fit.profile[[a == b for a, b in fit.profile.partitions]]
    np.testing.assert_allclose(
        diagonal.log_likelihood, shared.profile.log_likelihood, atol=1e-9
    )
    assert (
        fit.diagnostics["log_likelihood"] >= shared.profile.log_likelihood.max() - 1e-9
    )


def test_width_and_step_limit():
    """Check the exact 10–90 percent width and limiting step away from cutoffs."""
    tau = np.array([0.2, -0.4])
    width = np.array([0.8, 1.6])
    for j in range(2):
        z = tau[j] + np.array([-0.5, 0.5]) * width[j]
        got = curve_values(z, "sigmoid", tau, width, 2)[:, j]
        np.testing.assert_allclose(got, [0.1, 0.9])
    z = np.array([-2.0, 0.0, 2.0])
    np.testing.assert_allclose(
        curve_values(z, "sigmoid", tau, np.full(2, 1e-6), 2),
        curve_values(z, "step", tau, None, 2),
    )


def test_bootstrap_replay_and_display_mutation():
    """Replay complete bootstrap fits independently of mutable display estimates."""
    tree, data = fixed_example()
    null = tree.pcm.pgls_threshold(["a", "b"], "x", data=data, lambda_=0.4)
    alt = tree.pcm.pgls_threshold(
        ["a", "b"], "x", data=data, lambda_=0.4, cutoffs="response_specific"
    )
    got = compare_pgls_shapes(null, alt, nrep=3, seed=512)
    rng = np.random.default_rng(512)
    C = 0.4 * alt._data.kernel + 0.6 * np.diag(alt._data.kernel.diagonal())
    L = np.linalg.cholesky(C)
    S = np.linalg.cholesky(null.sigma)
    expected = []
    for i in range(3):
        simulated = data.copy()
        simulated[["a", "b"]] = (
            null.fittedvalues.to_numpy() + L @ rng.normal(size=(14, 2)) @ S.T
        )
        a = tree.pcm.pgls_threshold(["a", "b"], "x", data=simulated, lambda_=0.4)
        b = tree.pcm.pgls_threshold(
            ["a", "b"], "x", data=simulated, lambda_=0.4, cutoffs="response_specific"
        )
        expected.append(
            2 * (b.diagnostics["log_likelihood"] - a.profile.log_likelihood.max())
        )
    np.testing.assert_allclose(got.replicates.statistic, expected, atol=1e-8)
    alt.cutoff[:] = 100
    alt.params[:] = 999
    repeat = compare_pgls_shapes(null, alt, nrep=3, seed=512)
    np.testing.assert_array_equal(got.replicates.statistic, repeat.replicates.statistic)


def latent_fixture(
    shape="step", cutoffs="response_specific", known=False, fixed=False, missing=False
):
    """Build an independent small assay fixture and optionally fixed parameters."""
    pytest.importorskip("pyro")
    from toytree.pcm.src.regression.pgls_hierarchical import _prepare_adapter

    tree = toytree.tree("((a:.6,b:.6):.4,(c:.7,d:.7):.3);")
    rng = np.random.default_rng(513)
    obs = {
        "rna": pd.DataFrame(
            [
                dict(
                    species=s,
                    sample=f"{s}_{j}",
                    x=rng.normal(),
                    y=rng.normal(),
                    z=rng.normal(),
                )
                for s in tree.get_tip_labels()
                for j in range(3)
            ]
        )
    }
    if missing:
        for i, trait in enumerate(["x", "y", "z"]):
            obs["rna"].loc[i, trait] = np.nan
        obs["rna"].loc[3, ["x", "y", "z"]] = np.nan
    spec = {"rna": dict(traits=["x", "y", "z"], covariance="correlated", pooling=0)}
    errors = (
        {
            "rna": {
                row["sample"]: pd.DataFrame(
                    [[0.3, 0.05, 0], [0.05, 0.4, 0.1], [0, 0.1, 0.4]],
                    index=["x", "y", "z"],
                    columns=["x", "y", "z"],
                )
                for _, row in obs["rna"].iterrows()
            }
        }
        if known
        else None
    )
    params = (
        dict(
            beta=np.array([[0.2, -0.1], [0.7, -0.8]]),
            predictor_mean=np.array([0.0]),
            predictor_cov=np.array([[1.0]]),
            residual_cov=np.array([[0.4, 0.1], [0.1, 0.5]]),
        )
        if fixed
        else {}
    )
    a = _prepare_adapter(
        tree,
        ["y", "z"],
        ["x"],
        obs,
        spec,
        None,
        "~1",
        errors,
        None,
        0.5,
        (0, 1),
        1.0,
        None,
        params,
    )
    model = LatentCurveSampler(a, shape, cutoffs, (-2.0, 2.0), (np.log(1.0), 1.0))
    current = model.initialize(rng)
    return model, current, rng, (tree, obs, spec, errors, params)


@pytest.mark.parametrize("missing", [False, True])
def test_raw_assay_density_and_linear_joint_density(missing):
    """Compare compressed observation factors with raw specimen likelihoods."""
    model, c, rng, (_, obs, _, _, _) = latent_fixture("linear", missing=missing)
    cache = model.cache(c["state"])
    out = cache["out"]
    raw = 0
    for _, row in obs["rna"].iterrows():
        i = model.data.tips.index(row.species)
        value = row[["x", "y", "z"]].to_numpy(float)
        present = np.flatnonzero(np.isfinite(value))
        if len(present):
            raw += multivariate_normal.logpdf(
                value[present],
                mean=np.r_[c["Z"][i], c["Y"][i]][present],
                cov=out["within_cov"]["rna"][i][np.ix_(present, present)],
            )
    assert raw == pytest.approx(
        model.observation_loglik(c["Z"], c["Y"], cache), abs=1e-10
    )
    mean = model.mean(c["Z"], out["beta"], c["tau"], c["widths"])
    ref = (
        raw
        + cache["prior"]
        + multivariate_normal.logpdf(
            c["Z"].ravel(),
            mean=np.tile(out["predictor_mean"], model.n),
            cov=np.kron(model.kz, out["predictor_cov"]),
        )
        + multivariate_normal.logpdf(
            c["Y"].ravel(), mean=mean.ravel(), cov=np.linalg.inv(cache["Qy"])
        )
    )
    assert model.log_density(
        c["Z"], c["Y"], cache, c["tau"], c["widths"]
    ) == pytest.approx(ref, abs=1e-10)


def test_cutoff_interval_prior_mass_against_dense_enumeration():
    """Verify cutoff pairs receive likelihood times prior interval mass."""
    model, c, rng, _ = latent_fixture()
    c["Z"][:, 0] = [-1.6, -0.8, 0.1, 0.3]
    cache = model.cache(c["state"])
    breaks, indices, lw = model.cutoff_weights(c["Z"], c["Y"], cache, c["widths"])
    expected = []
    for i, j in indices:
        tau = np.array(
            [(breaks[i] + breaks[i + 1]) / 2, (breaks[j] + breaks[j + 1]) / 2]
        )
        mean = (
            model.data.design @ cache["out"]["beta"][:1]
            + (c["Z"] > tau) * cache["out"]["beta"][1]
        )
        ll = multivariate_normal.logpdf(
            c["Y"].ravel(), mean=mean.ravel(), cov=np.linalg.inv(cache["Qy"])
        )
        expected.append(
            ll + np.log((breaks[i + 1] - breaks[i]) * (breaks[j + 1] - breaks[j]) / 16)
        )
    expected = np.array(expected)
    expected -= logsumexp(expected)
    np.testing.assert_allclose(lw, expected, atol=1e-10)
    # The prior includes outer empty regimes: no hidden five-species restriction.
    assert len(indices) == 25


def test_interval_tail_masses():
    """Retain accurate truncated Gaussian masses in extreme tails."""
    assert normal_interval_logmass(-np.inf, 0) == pytest.approx(np.log(0.5))
    assert normal_interval_logmass(8, 9) == pytest.approx(
        np.log(norm.sf(8) - norm.sf(9))
    )
    assert normal_interval_logmass(-9, -8) == pytest.approx(
        normal_interval_logmass(8, 9)
    )


def test_linear_reduction_to_analytic_population_posterior():
    """Recover analytic Gaussian conditional population moments."""
    from toytree.pcm.src.regression._pgls_hierarchical_model import (
        population_condition,
    )

    model, c, rng, _ = latent_fixture("linear", known=True, fixed=True)
    out = model.cache(c["state"])["out"]
    mean, cov = population_condition(model.data, out, 1.0)
    draws = []
    for i in range(4500):
        c = model.sweep(c, rng)
        if i >= 500:
            draws.append(np.column_stack([c["Z"], c["Y"]]).ravel())
    draws = np.array(draws)
    np.testing.assert_allclose(draws.mean(0), mean.ravel(), atol=0.07)
    np.testing.assert_allclose(np.cov(draws.T), cov, atol=0.035)


@pytest.mark.parametrize("known", [False, True])
def test_linear_marginal_density_matches_existing_model(known):
    """Joint minus conditional density recovers the existing affine marginal."""
    from toytree.pcm.src.regression._pgls_hierarchical_model import (
        population_condition,
    )

    model, current, rng, _ = latent_fixture("linear", known=known)
    for _ in range(3):
        cache = model.cache(current["state"])
        mean, covariance = population_condition(model.data, cache["out"], 1.0)
        population = np.column_stack([current["Z"], current["Y"]]).ravel()
        conditional = multivariate_normal.logpdf(population, mean.ravel(), covariance)
        joint = model.log_density(
            current["Z"], current["Y"], cache, current["tau"], current["widths"]
        )
        adapter = model.adapter
        tensor_out, _ = adapter.decode(
            {k: adapter.tensor(v) for k, v in current["state"].items()}
        )
        marginal = float(adapter.log_likelihood(tensor_out))
        assert joint - cache["prior"] - conditional == pytest.approx(marginal, abs=1e-9)
        current = model.sweep(current, rng)


def test_restart_and_all_shapes(tmp_path):
    """Preserve saved streams across restart for all response functions."""
    model, c, rng, (tree, obs, spec, errors, fixed) = latent_fixture(
        known=True, fixed=True
    )
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import (
        pgls_nonlinear_hierarchical,
        resume_pgls_nonlinear,
    )

    for shape in ("step", "sigmoid", "linear"):
        kwargs = dict(
            assay_spec=spec,
            error_cov=errors,
            fixed=fixed,
            shape=shape,
            cutoff_bounds=(-2, 2),
            lambda_=0.5,
            num_chains=2,
            warmup_steps=3,
            seed=15,
        )
        first = pgls_nonlinear_hierarchical(
            tree, ["y", "z"], "x", obs, num_samples=6, **kwargs
        )
        assert first.complete, first.failures
        path = tmp_path / (shape + ".pkl")
        first.save_checkpoint(path)
        continued = resume_pgls_nonlinear(path, num_samples=4)
        straight = pgls_nonlinear_hierarchical(
            tree, ["y", "z"], "x", obs, num_samples=10, **kwargs
        )
        for key in continued.draws:
            np.testing.assert_array_equal(continued.draws[key], straight.draws[key])
        assert not continued.converged


def test_joint_prediction_conditioning_and_no_leakage():
    """Check joint prediction against dense Gaussian conditioning and masking."""
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import (
        pgls_nonlinear_hierarchical,
    )
    from toytree.pcm.src.regression.pgls_nonlinear_prediction import (
        integrated_predictive_loglik,
        joint_predictive_loglik,
        mask_fold,
    )

    model, c, rng, (tree, obs, spec, errors, fixed) = latent_fixture(
        known=True, fixed=True
    )
    heldout = ["d"]
    train = mask_fold(obs, ["y", "z"], heldout)
    changed = copy.deepcopy(obs)
    changed["rna"].loc[changed["rna"].species.isin(heldout), ["y", "z"]] = 999
    pd.testing.assert_frame_equal(
        train["rna"], mask_fold(changed, ["y", "z"], heldout)["rna"]
    )
    kwargs = dict(
        assay_spec=spec,
        error_cov=errors,
        fixed=fixed,
        lambda_=0.5,
        num_chains=1,
        num_samples=5,
        warmup_steps=2,
        shape="linear",
        seed=35,
    )
    fit = pgls_nonlinear_hierarchical(tree, ["y", "z"], "x", train, **kwargs)
    ll, n = joint_predictive_loglik(fit, obs, heldout, errors)
    assert n == 6
    expected = np.zeros_like(ll)
    for _, row in obs["rna"][obs["rna"].species.isin(heldout)].iterrows():
        i = fit.retained_tips.index(row.species)
        R = errors["rna"][row["sample"]].to_numpy()
        for d in range(5):
            mean = fit.draws["population"][0, d, i]
            value = row[["x", "y", "z"]].to_numpy(float)
            expected[0, d] += multivariate_normal.logpdf(
                value, mean=mean, cov=R
            ) - norm.logpdf(value[0], loc=mean[0], scale=np.sqrt(R[0, 0]))
    np.testing.assert_allclose(ll, expected, atol=1e-10)
    # Independent dense joint conditioning, followed by replicate observation
    # expansion, verifies the analytically integrated held-out process.
    integrated, n = integrated_predictive_loglik(fit, obs, heldout, errors)
    from scipy.linalg import block_diag

    tips = fit.retained_tips
    test = tips.index("d")
    train = [i for i in range(4) if i != test]
    ti = np.array([2 * i + j for i in train for j in range(2)])
    hi = np.array([2 * test, 2 * test + 1])
    K = fit._checkpoint["data"].kernel.copy() * 0.5
    np.fill_diagonal(K, np.diag(fit._checkpoint["data"].kernel))
    full = np.kron(K, fixed["residual_cov"])
    gain = full[np.ix_(hi, ti)] @ np.linalg.inv(full[np.ix_(ti, ti)])
    V = full[np.ix_(hi, hi)] - gain @ full[np.ix_(ti, hi)]
    for d in range(5):
        latent = fit.draws["population"][0, d]
        mean = fixed["beta"][0] + latent[:, :1] * fixed["beta"][1]
        cond = mean[test] + gain @ (latent[train, 1:] - mean[train]).ravel()
        ys, means, noise = [], [], []
        for _, row in obs["rna"][obs["rna"].species == "d"].iterrows():
            R = errors["rna"][row["sample"]].to_numpy()
            means.extend(cond + R[1:, 0] / R[0, 0] * (row.x - latent[test, 0]))
            ys.extend([row.y, row.z])
            noise.append(R[1:, 1:] - np.outer(R[1:, 0], R[0, 1:]) / R[0, 0])
        dense = np.tile(V, (3, 3)) + block_diag(*noise)
        expected[0, d] = multivariate_normal.logpdf(ys, mean=means, cov=dense)
    np.testing.assert_allclose(integrated, expected, atol=1e-10)


def test_single_predictor_allocation_against_quadrature():
    """Verify exact allocation weights and empirical conditional draws."""
    from scipy.integrate import quad

    model, c, rng, _ = latent_fixture(known=True, fixed=True)
    cache = model.cache(c["state"])
    tau = np.array([-0.3, 0.6])
    Z = c["Z"].copy()

    # Update one coordinate only to isolate its exact conditional distribution.
    class OneTip(np.random.Generator):
        def permutation(self, n):
            return np.array([0])

    P = cache["P"]
    Q = cache["Qz"] + P[np.ix_(model.iz, model.iz)]
    rhs = (
        cache["Qz"] @ np.tile(cache["out"]["predictor_mean"], model.n)
        + cache["h"][model.iz]
        - P[np.ix_(model.iz, model.iy)] @ c["Y"].ravel()
    )
    mu = (rhs[0] - Q[0] @ Z.ravel() + Q[0, 0] * Z[0, 0]) / Q[0, 0]
    sd = np.sqrt(1 / Q[0, 0])
    edges = np.r_[-np.inf, tau, np.inf]
    reference = []
    for lo, hi in zip(edges[:-1], edges[1:]):

        def density(v):
            z = Z.copy()
            z[0, 0] = v
            return norm.pdf(v, loc=mu, scale=sd) * np.exp(
                model.response_loglik(z, c["Y"], cache, tau, c["widths"])
            )

        reference.append(quad(density, lo, hi, epsabs=1e-20)[0])
    reference = np.array(reference)
    reference /= reference.sum()
    computed = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        z = Z.copy()
        z[0, 0] = (
            hi - 1 if np.isneginf(lo) else lo + 1 if np.isposinf(hi) else (lo + hi) / 2
        )
        computed.append(
            normal_interval_logmass((lo - mu) / sd, (hi - mu) / sd)
            + model.response_loglik(z, c["Y"], cache, tau, c["widths"])
        )
    np.testing.assert_allclose(
        np.exp(computed - logsumexp(computed)), reference, atol=1e-9
    )
    stream = OneTip(np.random.PCG64(714))
    samples = np.array(
        [
            model.step_predictors(Z.copy(), c["Y"], cache, tau, c["widths"], stream)[
                0, 0
            ]
            for _ in range(4000)
        ]
    )
    probabilities = np.histogram(samples, bins=edges)[0] / len(samples)
    assert np.all(
        np.abs(probabilities - reference)
        < 4 * np.sqrt(reference * (1 - reference) / len(samples)) + 0.003
    )


def test_numpy_prior_decode_matches_existing_adapter():
    """Match transformed priors including correlation Jacobians."""
    model, c, rng, _ = latent_fixture()
    for _ in range(5):
        state = {k: v + rng.normal(0, 0.3, size=v.shape) for k, v in c["state"].items()}
        out, prior = model.decode(state)
        a = model.adapter
        ref, lp = a.decode({k: a.tensor(v) for k, v in state.items()})
        assert prior == pytest.approx(float(lp), abs=1e-10)
        for key in out:
            if isinstance(out[key], dict):
                for name in out[key]:
                    np.testing.assert_allclose(
                        out[key][name], ref[key][name].numpy(), atol=1e-12
                    )
            else:
                np.testing.assert_allclose(out[key], ref[key].numpy(), atol=1e-12)


def test_original_units_for_nonlinear_location_width_and_amplitude():
    """Return latent means, amplitudes and transition parameters in original units."""
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import _original_draw

    model, c, rng, _ = latent_fixture("sigmoid")
    model.data.center = np.array([10.0, 4.0, -3.0])
    model.data.scale = np.array([2.0, 3.0, 5.0])
    raw = model.decode(c["state"])[0]
    draw = _original_draw(model, c)
    np.testing.assert_allclose(draw["cutoff"], 2 * c["tau"] + 10)
    np.testing.assert_allclose(draw["width"], 2 * c["widths"])
    np.testing.assert_allclose(draw["beta"][1], raw["beta"][1] * [3.0, 5.0])
    np.testing.assert_allclose(
        draw["population"],
        np.column_stack([c["Z"], c["Y"]]) * [2.0, 3.0, 5.0] + [10.0, 4.0, -3.0],
    )


def test_fixed_sigmoid_and_branch_units():
    """Preserve curve estimates under normalized branch rescaling."""
    tree, data = fixed_example()
    kwargs = dict(
        responses=["a", "b"],
        predictor="x",
        data=data,
        cutoff_bounds=(-1, 1),
        width_bounds=(0.1, 3),
        lambda_=0.4,
    )
    fit = tree.pcm.pgls_sigmoid(**kwargs)
    scaled = tree.mod.edges_scale_to_root_height(11)
    other = scaled.pcm.pgls_sigmoid(**kwargs)
    np.testing.assert_allclose(fit.fittedvalues, other.fittedvalues, atol=1e-4)
    assert len(fit.width) == 2
    assert fit.specification["width_bounds"] == (0.1, 3.0)
    assert "boundary" in fit.profile


def test_optional_dependencies_remain_lazy():
    """Access public interfaces without importing optional Bayesian dependencies."""
    import subprocess
    import sys

    code = (
        "import sys,toytree; f=toytree.pcm.pgls_nonlinear_hierarchical; "
        "assert 'torch' not in sys.modules; assert 'pyro' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_free_lambda_specific_fit_and_failure_withholding(monkeypatch):
    """Retain free-lambda search failures and withhold affected inference."""
    import toytree.pcm.src.regression.pgls_curve as module

    tree, data = fixed_example()
    specific = tree.pcm.pgls_threshold(
        ["a", "b"], "x", data=data, cutoffs="response_specific"
    )
    assert specific.complete
    assert 0 <= specific.diagnostics["lambda_"] <= 1
    null = specific.linear_fit()
    original = module._curve_search

    def incomplete(*args, **kwargs):
        result = list(original(*args, **kwargs))
        result[-1] = False
        return tuple(result)

    monkeypatch.setattr(module, "_curve_search", incomplete)
    result = module.compare_pgls_shapes(null, specific, nrep=2, seed=74)
    assert not result.complete and result.pvalue is None and result.mcse is None
    assert len(result.replicates) == 2 and not result.replicates.success.any()
    assert len(result.partitions) > 0


def test_holm_preserves_incomplete_family():
    """Adjust only complete prespecified test families."""
    from types import SimpleNamespace

    from toytree.pcm.src.regression.pgls_curve import adjust_pgls_comparisons

    family = {
        str(i): SimpleNamespace(pvalue=p, complete=True)
        for i, p in enumerate([0.01, 0.03, 0.04])
    }
    table = adjust_pgls_comparisons(family)
    np.testing.assert_allclose(table.pvalue_holm, [0.03, 0.06, 0.06])
    family["1"].complete = False
    assert adjust_pgls_comparisons(family).pvalue_holm.isna().all()
    assert adjust_pgls_comparisons({}).empty


def test_uncertain_affine_nuisance_and_partial_missing_assays():
    """Support uncertain affine nuisances and partial assay missingness."""
    pytest.importorskip("pyro")
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import (
        pgls_nonlinear_hierarchical,
    )

    tree = toytree.rtree.unittree(8, seed=761)
    rng = np.random.default_rng(762)
    rows = [
        dict(
            species=s,
            sample=f"{s}_{j}",
            x=rng.normal(),
            leaf=rng.normal(),
            a=rng.normal(),
            b=rng.normal(),
        )
        for s in tree.get_tip_labels()
        for j in range(3)
    ]
    table = pd.DataFrame(rows)
    obs = {
        "flower": table[["species", "sample", "x", "a", "b"]].copy(),
        "leaf": table[["species", "sample", "leaf"]].copy(),
    }
    obs["flower"].loc[0, "a"] = np.nan
    obs["flower"].loc[3, "b"] = np.nan
    obs["leaf"].loc[obs["leaf"].species == "r0", "leaf"] = np.nan
    spec = {
        "flower": dict(traits=["x", "a", "b"], covariance="correlated", pooling=0.35),
        "leaf": dict(traits=["leaf"], pooling=0.35),
    }
    fit = pgls_nonlinear_hierarchical(
        tree,
        ["a", "b"],
        "x",
        obs,
        assay_spec=spec,
        nuisance_predictors=["leaf"],
        shape="sigmoid",
        cutoffs="response_specific",
        cutoff_bounds=(-2, 2),
        num_chains=1,
        warmup_steps=2,
        num_samples=3,
        seed=764,
    )
    assert fit.complete, fit.failures
    assert fit.draws["beta"].shape == (1, 3, 3, 2)
    assert fit.draws["population"].shape == (1, 3, 8, 4)


def test_failed_initialization_preserves_its_own_random_stream(monkeypatch, tmp_path):
    """Resume a failed chain initialization with its own saved stream."""
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import (
        pgls_nonlinear_hierarchical,
        resume_pgls_nonlinear,
    )

    model, c, rng, (tree, obs, spec, errors, fixed) = latent_fixture(
        known=True, fixed=True
    )
    kwargs = dict(
        assay_spec=spec,
        error_cov=errors,
        fixed=fixed,
        shape="step",
        cutoff_bounds=(-2, 2),
        lambda_=0.5,
        num_chains=2,
        warmup_steps=2,
        num_samples=6,
        seed=913,
    )
    original = LatentCurveSampler.initialize
    counter = [0]

    def fail_second(self, stream):
        counter[0] += 1
        if counter[0] == 2:
            stream.normal(size=13)
            raise RuntimeError("deliberate initialization failure")
        return original(self, stream)

    monkeypatch.setattr(LatentCurveSampler, "initialize", fail_second)
    interrupted = pgls_nonlinear_hierarchical(tree, ["y", "z"], "x", obs, **kwargs)
    assert not interrupted.complete and len(interrupted.failures) == 1
    path = tmp_path / "failed.pkl"
    interrupted.save_checkpoint(path)
    monkeypatch.setattr(LatentCurveSampler, "initialize", original)
    resumed = resume_pgls_nonlinear(path)
    straight = pgls_nonlinear_hierarchical(tree, ["y", "z"], "x", obs, **kwargs)
    assert resumed.complete and len(resumed.failures) == 1
    for key in straight.draws:
        np.testing.assert_array_equal(resumed.draws[key], straight.draws[key])


def test_resume_fit_validates_data_and_priors(tmp_path):
    """Reusing a checkpoint cannot silently substitute old assay measurements."""
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import (
        pgls_nonlinear_hierarchical,
    )

    model, c, rng, (tree, obs, spec, errors, fixed) = latent_fixture(
        known=True, fixed=True
    )
    path = tmp_path / "matched.pkl"
    kwargs = dict(
        assay_spec=spec,
        error_cov=errors,
        fixed=fixed,
        shape="step",
        cutoff_bounds=(-2, 2),
        lambda_=0.5,
        num_chains=2,
        warmup_steps=2,
        num_samples=6,
        seed=57,
        checkpoint_path=path,
    )
    first = pgls_nonlinear_hierarchical(tree, ["y", "z"], "x", obs, **kwargs)
    second = pgls_nonlinear_hierarchical(
        tree, ["y", "z"], "x", obs, resume=True, **kwargs
    )
    np.testing.assert_array_equal(first.draws["population"], second.draws["population"])
    changed = copy.deepcopy(obs)
    changed["rna"].loc[0, "x"] += 1
    with pytest.raises(toytree.utils.ToytreeError, match="Checkpoint data"):
        pgls_nonlinear_hierarchical(
            tree, ["y", "z"], "x", changed, resume=True, **kwargs
        )
    with pytest.raises(toytree.utils.ToytreeError, match="Checkpoint data"):
        pgls_nonlinear_hierarchical(
            tree,
            ["y", "z"],
            "x",
            obs,
            resume=True,
            **{**kwargs, "cutoff_bounds": (-3, 3)},
        )


def test_actual_clade_refit_and_training_scaling_leakage():
    """Changing withheld outcomes cannot change its fold's posterior or scaling."""
    from toytree.pcm.src.regression.pgls_nonlinear_prediction import (
        cross_validate_pgls_nonlinear,
        training_fixed_design,
    )

    _, _, _, (tree, obs, spec, errors, _) = latent_fixture(known=True)
    settings = dict(
        assay_spec=spec,
        error_cov=errors,
        covariates=pd.DataFrame(
            {"age": [0.0, 1.0, 2.0, 1000.0]}, index=tree.get_tip_labels()
        ),
        formula="~center(age)",
        models={
            "linear": {"shape": "linear", "lambda_": 0.5},
            "independent": {"shape": "linear", "lambda_": 0.0},
        },
        folds={tip: tip for tip in tree.get_tip_labels()},
        standardization="training",
        num_chains=2,
        num_samples=6,
        warmup_steps=2,
        seed=418,
    )
    prepared, labels = training_fixed_design(settings, tree.get_tip_labels(), ["d"])
    np.testing.assert_allclose(prepared["covariates"].iloc[:, 0], [-1, 0, 1, 999])
    assert labels["formula"] == "~center(age)"
    first = cross_validate_pgls_nonlinear(tree, ["y", "z"], "x", obs, **settings)
    changed = copy.deepcopy(obs)
    changed["rna"].loc[changed["rna"].species == "d", ["y", "z"]] += 100
    second = cross_validate_pgls_nonlinear(tree, ["y", "z"], "x", changed, **settings)
    assert first.failures.empty and second.failures.empty
    for name in settings["models"]:
        a, b = first.fits[("d", name)], second.fits[("d", name)]
        np.testing.assert_array_equal(a.draws["population"], b.draws["population"])
        assert a._checkpoint["data"].fingerprint == b._checkpoint["data"].fingerprint
        assert (
            a.specification["measurement_scale"] == b.specification["measurement_scale"]
        )
        assert (
            a.specification["measurement_center"]
            == b.specification["measurement_center"]
        )
    assert not first.differences.resolved_computation.any()


def test_specific_cutoffs_respect_label_and_response_permutations():
    """Species table order and response relabeling do not alter fitted likelihoods."""
    tree, data = fixed_example()
    kwargs = dict(cutoffs="response_specific", lambda_=0.4)
    a = tree.pcm.pgls_threshold(["a", "b"], "x", data=data, **kwargs)
    b = tree.pcm.pgls_threshold(["b", "a"], "x", data=data.iloc[::-1], **kwargs)
    np.testing.assert_allclose(
        a.diagnostics["log_likelihood"], b.diagnostics["log_likelihood"], atol=1e-7
    )
    np.testing.assert_allclose(a.cutoff.to_numpy(), b.cutoff.to_numpy()[::-1])


def test_parallel_checkpoint_keeps_serial_random_streams(tmp_path):
    """Running disjoint saved chains concurrently leaves every retained draw equal."""
    from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import (
        pgls_nonlinear_hierarchical,
    )
    from validation.pcm_inference.pgls_nonlinear.parallel_checkpoint import finish

    _, _, _, (tree, obs, spec, errors, fixed) = latent_fixture(known=True, fixed=True)
    fit = pgls_nonlinear_hierarchical(
        tree,
        ["y", "z"],
        "x",
        obs,
        assay_spec=spec,
        error_cov=errors,
        fixed=fixed,
        lambda_=0.5,
        shape="step",
        cutoff_bounds=(-2, 2),
        num_chains=2,
        warmup_steps=2,
        num_samples=6,
        seed=491,
    )
    serial = fit.continue_sampling(6)
    state = copy.deepcopy(fit._checkpoint)
    state["target_samples"] = 12
    path = tmp_path / "parallel.pkl"
    from toytree.pcm.src.regression._nonlinear_checkpoint import save_checkpoint
    save_checkpoint(state, path)
    parallel = finish(path, workers=2)
    assert parallel.complete
    for name in serial.draws:
        np.testing.assert_array_equal(serial.draws[name], parallel.draws[name])


def test_sigmoid_optimizer_retry_preserves_failure_record(monkeypatch):
    """A declared derivative-free retry can recover a failed line search."""
    import toytree.pcm.src.regression.pgls_curve as module

    original = module.minimize
    forced = []

    def fail_first(*args, **kwargs):
        result = original(*args, **kwargs)
        if kwargs.get("method") == "L-BFGS-B" and not forced:
            result.success = False
            result.message = "Deliberate line-search failure for recovery check"
            forced.append(True)
        return result

    monkeypatch.setattr(module, "minimize", fail_first)
    tree, data = fixed_example()
    fit = tree.pcm.pgls_sigmoid(
        ["a", "b"],
        "x",
        data=data,
        lambda_=0.4,
        cutoff_bounds=(-1, 1),
        width_bounds=(0.1, 3),
    )
    attempts = fit.profile.iloc[0].optimizer_attempts
    assert len(attempts) == 2
    assert not attempts[0]["success"] and attempts[1]["success"]
    assert "Deliberate" in attempts[0]["message"]
    assert fit.profile.iloc[0].success


def test_bootstrap_monte_carlo_interval_at_endpoints():
    """Zero estimated MCSE at a tail endpoint must not imply zero uncertainty."""
    from toytree.pcm.src.regression.pgls_threshold import PCMThresholdBootstrapResult

    result = PCMThresholdBootstrapResult(
        1.0,
        1.0,
        0.0,
        True,
        pd.DataFrame({"statistic": np.ones(199)}),
        pd.DataFrame(),
    )
    np.testing.assert_allclose(result.mc_interval, [0.025 ** (1 / 199), 1.0])
    result.replicates["statistic"] = 0.0
    np.testing.assert_allclose(result.mc_interval, [0.0, 1 - 0.025 ** (1 / 199)])
    result.complete = False
    assert result.mc_interval is None
