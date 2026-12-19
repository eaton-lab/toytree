"""Independent edge-transition and dense references for diagonal OU moments."""

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import block_diag
from scipy.stats import multivariate_normal

import toytree
from toytree.pcm.src.continuous._multivariate_gaussian import (
    GaussianTreeGeometry,
    ou_covariance_blocks,
    profile_separable,
)


def edge_reference(tree, diffusion, alpha):
    """Sum independent edge innovations using numerical integration per trait pair."""
    p = len(alpha)
    propagation = np.zeros((tree.nnodes * p, (tree.nnodes - 1) * p))
    innovations = []
    for node in tree[:-1]:
        innovations.append(
            np.array(
                [
                    [
                        diffusion[i, j]
                        * quad(
                            lambda t: np.exp(-(alpha[i] + alpha[j]) * t),
                            0,
                            node.dist,
                            epsabs=1e-13,
                        )[0]
                        for j in range(p)
                    ]
                    for i in range(p)
                ]
            )
        )
    for node in tree:
        duration, cursor = 0.0, node
        while cursor.up is not None:
            propagation[
                node.idx * p : (node.idx + 1) * p, cursor.idx * p : (cursor.idx + 1) * p
            ] = np.diag(np.exp(-alpha * duration))
            duration += cursor.dist
            cursor = cursor.up
    return propagation @ block_diag(*innovations) @ propagation.T


@pytest.mark.parametrize(
    "alpha", [[0.0, 0.0], [1e-18, 2e-18], [0.3, 0.3], [0.0, 2.0], [0.2, 3.0]]
)
def test_diagonal_ou_covariance_matches_independent_edge_integrals(alpha):
    """Compare tip and ancestral blocks on a non-ultrametric tree with a zero edge."""
    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):0,e:1.2);")
    geometry = GaussianTreeGeometry(tree)
    alpha = np.asarray(alpha)
    diffusion = np.array([[1.2, -0.35], [-0.35, 0.8]])
    reference = edge_reference(tree, diffusion, alpha)
    tips = geometry.time[: tree.ntips]
    covariance = ou_covariance_blocks(geometry.kernel, tips, tips, diffusion, alpha)
    np.testing.assert_allclose(covariance, reference[:10, :10], atol=1e-13, rtol=1e-13)
    for node in tree:
        cross = ou_covariance_blocks(
            geometry.shared_time(node.idx)[None, :],
            [geometry.time[node.idx]],
            tips,
            diffusion,
            alpha,
        )
        np.testing.assert_allclose(
            cross,
            reference[node.idx * 2 : node.idx * 2 + 2, :10],
            atol=1e-13,
            rtol=1e-13,
        )
    if alpha[0] == alpha[1]:
        scalar = ou_covariance_blocks(
            geometry.kernel, tips, tips, np.ones((1, 1)), alpha[:1]
        )
        np.testing.assert_allclose(covariance, np.kron(scalar, diffusion), atol=1e-13)


@pytest.mark.parametrize(
    "alpha, fixed",
    [(0.0, False), (0.0, True), (0.3, False), (0.3, True), (1e-18, True)],
)
def test_scalar_ou_profile_matches_dense_gls_and_density(alpha, fixed):
    """Verify profiled optima and R with independent GLS and an explicit density."""
    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    geometry = GaussianTreeGeometry(tree)
    times = geometry.time[: tree.ntips]
    y = np.array([[0.2, -0.4], [1.5, 0.1], [-0.8, 1.2], [0.4, 0.8], [1.1, -0.9]])
    kernel = edge_reference(tree, np.ones((1, 1)), np.array([alpha]))[:5, :5]
    weights = -np.expm1(-alpha * times) if fixed else np.ones(5)
    fit = profile_separable(y, kernel, weights)
    if weights.any():
        inverse_weights = np.linalg.solve(kernel, weights)
        optimum = inverse_weights @ y / (weights @ inverse_weights)
    else:
        optimum = np.zeros(2)
    residual = y - weights[:, None] * optimum
    diffusion = residual.T @ np.linalg.solve(kernel, residual) / len(y)
    ll = multivariate_normal.logpdf(
        y.ravel(),
        mean=(weights[:, None] * optimum).ravel(),
        cov=np.kron(kernel, diffusion),
    )
    assert fit["log_likelihood"] == pytest.approx(ll, abs=1e-12)
    np.testing.assert_allclose(fit["coefficient"], optimum, rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(fit["diffusion"], diffusion, rtol=1e-13, atol=1e-13)
    assert fit["rank"] == (2 if weights.any() else 0)


@pytest.mark.parametrize(
    "fixed, noisy", [(False, False), (True, False), (False, True), (True, True)]
)
def test_scalar_ou_one_trait_matches_existing_scalar_conventions(fixed, noisy):
    """Match the existing fixed-root/known-error regime model with one regime."""
    import pandas as pd

    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    data = pd.DataFrame(
        [0.2, 1.5, -0.8, 0.4, 1.1], index=tree.get_tip_labels(), columns=["size"]
    )
    root = 0.3 if fixed else None
    error = (
        {name: [[0.03 * (index + 1)]] for index, name in enumerate(data.index)}
        if noisy
        else None
    )
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data,
        "OU",
        root_states=[root] if fixed else None,
        error_cov=error,
        bounds_alpha=(0.0, 5.0),
        nstarts=2,
        seed=2,
    )
    regime = pd.Series("one", index=range(tree.nnodes))
    stderr = (
        pd.Series({key: np.sqrt(value[0][0]) for key, value in error.items()})
        if noisy
        else None
    )
    reference = tree.pcm.fit_continuous_regime_ml(
        data.iloc[:, 0],
        regime,
        "OU",
        root_state=root,
        y_stderr=stderr,
        bounds_alpha=(0.0, 5.0),
        nstarts=2,
        seed=2,
    )
    assert fit.converged and reference.converged
    assert fit.log_likelihood == pytest.approx(reference.log_likelihood, abs=1e-7)
    assert fit.R.iloc[0, 0] == pytest.approx(
        reference.parameter_table.sigma2.iloc[0], rel=2e-4, abs=2e-5
    )
    assert fit.A.iloc[0, 0] == pytest.approx(
        reference.parameter_table.alpha.iloc[0], rel=2e-4, abs=2e-5
    )
    assert fit.nparams == 3
    assert fit.root_states.iloc[0] == pytest.approx(reference.root_state, abs=2e-5)
    # Current fit_continuous_ml has no measurement-error argument or fixed root.
    if not fixed and not noisy:
        original = tree.pcm.fit_continuous_ml(
            data.iloc[:, 0], "OU", bounds_alpha=(0.0, 5.0)
        )
        assert fit.log_likelihood == pytest.approx(original.log_likelihood, abs=1e-8)
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, error_cov=error, model_fit=fit
    )
    scalar_asr = tree.pcm.infer_ancestral_states_continuous_regime_ml(
        data.iloc[:, 0], regime, y_stderr=stderr, model_fit=reference
    )
    np.testing.assert_allclose(result["data"], scalar_asr["data"], atol=2e-5, rtol=2e-4)


@pytest.mark.parametrize(
    "fixed, noisy", [(False, False), (True, False), (False, True), (True, True)]
)
@pytest.mark.parametrize("selection", ["scalar", "diagonal"])
def test_ou_conditional_blocks_and_fixed_rate_density_against_dense_reference(
    fixed, noisy, selection
):
    """Check fitted linear means and ASR using independent edge-integrated moments."""
    import pandas as pd

    from toytree.pcm.src.continuous.fit_multivariate_continuous_ml import (
        MultivariateGaussianModel,
    )

    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    data = pd.DataFrame(
        [[0.2, -0.4], [1.5, 0.1], [-0.8, 1.2], [0.4, 0.8], [1.1, -0.9]],
        index=tree.get_tip_labels(),
        columns=["length", "mass"],
    )
    root = np.array([0.3, -0.2]) if fixed else None
    error = (
        {
            name: np.array([[0.03, -0.01], [-0.01, 0.07]]) * (index + 1)
            for index, name in enumerate(data.index)
        }
        if noisy
        else None
    )
    model = MultivariateGaussianModel(
        tree, data, "OU", error, root, selection, (0.0, 5.0)
    )
    diffusion = np.array([[1.2, 0.35], [0.35, 0.8]])
    alpha = np.array([0.4, 0.4] if selection == "scalar" else [0.1, 0.9])
    scaled_diffusion = (
        diffusion / model.scales[:, None] / model.scales[None, :] * model.time_scale
    )
    fit = model.evaluate(scaled_diffusion, alpha * model.time_scale)
    covariance = edge_reference(tree, diffusion, alpha)
    observation = covariance[:10, :10] + (block_diag(*error.values()) if noisy else 0)
    times = model.geometry.time
    weights = -np.expm1(-times[:, None] * alpha) if fixed else np.ones((tree.nnodes, 2))
    design = (weights[:, :, None] * np.eye(2)[None, :, :]).reshape(tree.nnodes * 2, 2)
    offset = (
        (np.exp(-times[:, None] * alpha) * root).ravel()
        if fixed
        else np.zeros(tree.nnodes * 2)
    )
    x = design[:10]
    coefficient = np.linalg.solve(
        x.T @ np.linalg.solve(observation, x),
        x.T @ np.linalg.solve(observation, data.to_numpy().ravel() - offset[:10]),
    )
    mean = offset + design @ coefficient
    ll = multivariate_normal.logpdf(
        data.to_numpy().ravel(), mean=mean[:10], cov=observation
    )
    assert fit["log_likelihood"] == pytest.approx(ll, abs=1e-12)
    optimum = model.origin + fit["coefficient"] * model.scales
    np.testing.assert_allclose(optimum, coefficient, atol=1e-13)
    fitted_root = root if fixed else optimum
    means, blocks = model.condition(diffusion, fitted_root, alpha, optimum)
    expected_means = mean + covariance[:, :10] @ np.linalg.solve(
        observation, data.to_numpy().ravel() - mean[:10]
    )
    expected_covariance = covariance - covariance[:, :10] @ np.linalg.solve(
        observation, covariance[:10]
    )
    np.testing.assert_allclose(means, expected_means.reshape(-1, 2), atol=1e-13)
    for index in range(tree.nnodes):
        np.testing.assert_allclose(
            blocks[index],
            expected_covariance[2 * index : 2 * index + 2, 2 * index : 2 * index + 2],
            atol=1e-13,
        )


def test_fixed_root_near_bm_optima_preserve_finite_drift():
    """Retain finite drift from tiny OU weights and huge fitted optima."""
    import pandas as pd

    from toytree.pcm.src.continuous.fit_multivariate_continuous_ml import (
        MultivariateGaussianModel,
    )

    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    data = pd.DataFrame(
        [[1.3, -0.1], [3.2, 0.5], [-0.2, 1.9], [1.7, 1.4], [2.8, -0.3]],
        index=tree.get_tip_labels(),
        columns=["length", "mass"],
    )
    model = MultivariateGaussianModel(
        tree, data, "OU", None, [1.0, -0.3], "scalar", (0.0, 5.0)
    )
    alpha = np.full(2, 1e-18)
    fit = model.evaluate(None, alpha * model.time_scale)
    optimum = model.origin + fit["coefficient"] * model.scales
    diffusion = (
        fit["diffusion"]
        * model.scales[:, None]
        * model.scales[None, :]
        / model.time_scale
    )
    assert np.max(abs(optimum)) > 1e17
    means, blocks = model.condition(diffusion, model.root_input, alpha, optimum)
    times = model.geometry.time
    # The alpha->0, alpha*theta finite limit is Brownian drift from the fixed root.
    drift = optimum * alpha
    prior = model.root_input + times[:, None] * drift
    covariance = edge_reference(tree, diffusion, np.zeros(2))
    expected = prior.ravel() + covariance[:, :10] @ np.linalg.solve(
        covariance[:10, :10], (data.to_numpy() - prior[:5]).ravel()
    )
    np.testing.assert_allclose(means, expected.reshape(-1, 2), atol=1e-12)
    assert np.isfinite(blocks).all()


def test_scalar_ou_explicit_bounds_rank_and_inactive_optima():
    """An exact zero-alpha fixed-root candidate has no estimable optimum."""
    import pandas as pd

    from toytree.pcm.src.continuous.fit_multivariate_continuous_ml import (
        MultivariateGaussianModel,
    )

    tree = toytree.rtree.unittree(ntips=16, treeheight=1.0, seed=5)
    data = tree.pcm.simulate_multivariate_continuous_trait(
        params=[[1.0, 0.4], [0.4, 1.0]], root_states=[0.0, 0.0], tips_only=True, seed=5
    )
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, "OU", root_states=[0.0, 0.0], bounds_alpha=(0.0, 2.0), nstarts=2, seed=5
    )
    assert {"alpha=0", "alpha=2"}.issubset(set(fit.optimizer_starts.start))
    assert fit.nparams == 6
    model = MultivariateGaussianModel(
        tree, data, "OU", None, [0.0, 0.0], "scalar", (0.0, 2.0)
    )
    zero = model.evaluate(None, np.zeros(2))
    assert zero["rank"] == 0 and not zero["active"].any()
    bm = tree.pcm.fit_multivariate_continuous_ml(data, root_states=[0.0, 0.0])
    assert zero["log_likelihood"] == pytest.approx(bm.log_likelihood, abs=1e-12)
    assert fit.log_likelihood >= bm.log_likelihood - 1e-10
    # Fit reuse must carry OU model and nondefault bounds even with default args.
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, model_fit=fit
    )
    assert result["model_fit"] is fit
    comparison = tree.pcm.fit_multivariate_continuous_ml(
        data, "OU", bounds_alpha=(0.0, 2.0), nstarts=1
    )
    assert isinstance(comparison.R, pd.DataFrame)


def test_diagonal_ou_fit_matches_independent_joint_dense_optimizer():
    """Optimize an independent Gaussian density over means, R and two attractions."""
    from scipy.optimize import minimize

    tree = toytree.rtree.unittree(ntips=12, treeheight=2.0, seed=11)
    # Unequal terminal lengths retain information about separate attraction rates.
    for node in tree[: tree.ntips]:
        node._dist *= 1 + node.idx / 12
    tree._update()
    data = tree.pcm.simulate_multivariate_continuous_trait(
        "ou",
        params=(np.array([[1.0, 0.35], [0.35, 1.5]]), np.diag([0.4, 1.2])),
        root_states=[0.1, -0.3],
        tips_only=True,
        seed=22,
    )
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, "OU", selection="diagonal", bounds_alpha=(0.0, 3.0), nstarts=3, seed=22
    )

    # Reference covariance is assembled from independent edge innovations.
    def unpack(vector):
        lower = np.array([[np.exp(vector[2]), 0.0], [vector[3], np.exp(vector[4])]])
        return vector[:2], lower @ lower.T, np.asarray(vector[5:])

    def objective(vector):
        root, diffusion, alpha = unpack(vector)
        covariance = edge_reference(tree, diffusion, alpha)[:24, :24]
        return -multivariate_normal.logpdf(
            data.to_numpy().ravel(), mean=np.tile(root, 12), cov=covariance
        )

    references = [
        minimize(
            objective,
            np.r_[np.zeros(5), attraction],
            method="L-BFGS-B",
            jac="3-point",
            bounds=[(None, None)] * 5 + [(0.0, 3.0)] * 2,
            options={"maxiter": 1000, "ftol": 1e-14, "gtol": 1e-8},
        )
        for attraction in [[0.3, 0.8], [1.0, 1.0], [2.0, 0.3]]
    ]
    reference = min(references, key=lambda value: value.fun)
    root, diffusion, alpha = unpack(reference.x)
    assert fit.converged
    assert fit.log_likelihood == pytest.approx(-reference.fun, abs=1e-7)
    np.testing.assert_allclose(fit.root_states, root, atol=2e-4)
    np.testing.assert_allclose(fit.R, diffusion, atol=3e-4, rtol=3e-4)
    np.testing.assert_allclose(np.diag(fit.A), alpha, atol=2e-4)
    assert fit.nparams == 7
    assert {
        "alpha[0]=0",
        "alpha[0]=3",
        "alpha[1]=0",
        "alpha[1]=3",
        "all alpha=0",
        "all alpha=3",
    }.issubset(set(fit.optimizer_starts.start))
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, model_fit=fit
    )
    assert result["data"].shape == (tree.nnodes, 4)
    np.testing.assert_allclose(result["data"].iloc[:12, [0, 2]], data, atol=0)
    simulation = tree.pcm.simulate_multivariate_continuous_trait(
        "ou",
        params=fit.simulation_params,
        root_states=fit.root_states,
        optimum_states=fit.simulation_optimum,
        names=fit.trait_names,
        tips_only=True,
        seed=35,
    )
    assert simulation.shape == data.shape


def test_diagonal_ou_reduces_to_independent_traits_at_diagonal_diffusion():
    """A fixed diagonal R factorizes likelihood and all conditional node blocks."""
    import pandas as pd

    from toytree.pcm.src.continuous.fit_multivariate_continuous_ml import (
        MultivariateGaussianModel,
    )

    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    data = pd.DataFrame(
        [[0.2, -0.4], [1.5, 0.1], [-0.8, 1.2], [0.4, 0.8], [1.1, -0.9]],
        index=tree.get_tip_labels(),
        columns=["length", "mass"],
    )
    root = np.array([0.3, -0.2])
    alpha, diffusion = np.array([0.0, 1.2]), np.diag([1.1, 0.8])
    model = MultivariateGaussianModel(
        tree, data, "OU", None, root, "diagonal", (0.0, 3.0)
    )
    fit = model.evaluate(
        diffusion / model.scales[:, None] / model.scales[None, :] * model.time_scale,
        alpha * model.time_scale,
    )
    optimum = model.origin + fit["coefficient"] * model.scales
    means, blocks = model.condition(diffusion, root, alpha, optimum)
    total = 0.0
    for column in range(2):
        marginal = MultivariateGaussianModel(
            tree,
            data.iloc[:, [column]],
            "OU",
            None,
            root[column : column + 1],
            "scalar",
            (0.0, 3.0),
        )
        evaluated = marginal.evaluate(
            np.array(
                [
                    [
                        diffusion[column, column]
                        * marginal.time_scale
                        / marginal.scales[0] ** 2
                    ]
                ]
            ),
            alpha[column : column + 1] * marginal.time_scale,
        )
        total += evaluated["log_likelihood"]
        mu, var = marginal.condition(
            np.array([[diffusion[column, column]]]),
            root[column : column + 1],
            alpha[column : column + 1],
            optimum[column : column + 1],
        )
        np.testing.assert_allclose(means[:, column], mu[:, 0], atol=1e-13)
        np.testing.assert_allclose(blocks[:, column, column], var[:, 0, 0], atol=1e-13)
    assert fit["log_likelihood"] == pytest.approx(total, abs=1e-12)
    assert fit["rank"] == 1
    assert fit["active"].tolist() == [False, True]
    np.testing.assert_allclose(blocks[:, 0, 1], 0, atol=1e-13)


def test_one_trait_diagonal_fitter_and_ou_unit_transforms():
    """Trait-specific attraction reduces to scalar OU for p=1 in arbitrary units."""
    import pandas as pd

    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    data = pd.DataFrame(
        [0.2, 1.5, -0.8, 0.4, 1.1], index=tree.get_tip_labels(), columns=["size"]
    )
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, "OU", selection="diagonal", bounds_alpha=(0.0, 5.0), nstarts=1
    )
    scalar = tree.pcm.fit_multivariate_continuous_ml(
        data, "OU", bounds_alpha=(0.0, 5.0), nstarts=1
    )
    assert fit.log_likelihood == pytest.approx(scalar.log_likelihood, abs=1e-9)
    np.testing.assert_allclose(fit.R, scalar.R, atol=1e-5)
    np.testing.assert_allclose(fit.A, scalar.A, atol=1e-5)
    transformed = tree.copy()
    for node in transformed[:-1]:
        node._dist *= 1e5
    transformed._update()
    units = 1e7
    changed = transformed.pcm.fit_multivariate_continuous_ml(
        data * units, "OU", selection="diagonal", bounds_alpha=(0.0, 5e-5), nstarts=1
    )
    assert changed.log_likelihood == pytest.approx(
        fit.log_likelihood - tree.ntips * np.log(units), abs=1e-8
    )
    np.testing.assert_allclose(changed.R * 1e5 / units**2, fit.R, atol=1e-5)
    np.testing.assert_allclose(changed.A * 1e5, fit.A, atol=1e-5)
    np.testing.assert_allclose(changed.root_states / units, fit.root_states, atol=1e-6)


def test_short_optimizer_budget_retains_failed_candidates_and_seed_contract():
    """A small iteration limit is reported, and deterministic starts are reusable."""
    tree = toytree.rtree.unittree(ntips=12, treeheight=2.0, seed=11)
    data = tree.pcm.simulate_multivariate_continuous_trait(
        params=[[1.0, 0.3], [0.3, 1.5]],
        tips_only=True,
        seed=22,
    )
    options = dict(
        model="OU", selection="diagonal", bounds_alpha=(0.0, 3.0), nstarts=2, max_iter=1
    )
    first = tree.pcm.fit_multivariate_continuous_ml(data, seed=22, **options)
    second = tree.pcm.fit_multivariate_continuous_ml(
        data, seed=np.random.SeedSequence(22), **options
    )
    assert not first.optimizer_starts.converged.all()
    np.testing.assert_array_equal(
        first.optimizer_starts.log_likelihood, second.optimizer_starts.log_likelihood
    )
    assert first.log_likelihood == max(first.optimizer_starts.log_likelihood)
    assert (
        first.converged
        == first.optimizer_starts.loc[
            first.optimizer_starts.log_likelihood.idxmax(), "converged"
        ]
    )
    if not first.converged:
        with pytest.warns(UserWarning, match="did not converge"):
            tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
                data, model_fit=first
            )
        assert toytree.pcm.aic_table([first]).weight.isna().all()
