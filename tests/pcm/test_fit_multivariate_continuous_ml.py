"""Public multivariate BM contracts and independent known-error references."""

import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import block_diag
from scipy.optimize import minimize
from scipy.stats import multivariate_normal

import toytree
from toytree.pcm.src.continuous.fit_multivariate_continuous_ml import (
    MultivariateGaussianModel,
)
from toytree.utils import ToytreeError


def example():
    """Supply complete labels and independent traits on a non-ultrametric tree."""
    tree = toytree.tree("((a:0.1,b:0.5):0.7,(c:0.2,d:0.3):0.4,e:0.8);")
    data = pd.DataFrame(
        [[0.2, -0.4], [1.5, 0.1], [-0.8, 1.2], [0.4, 0.8], [1.1, -0.9]],
        index=tree.get_tip_labels(),
        columns=["length", "mass"],
    )
    return tree, data


def path_covariance(tree):
    """Independent all-node edge-incidence construction for reference tests only."""
    incidence = np.zeros((tree.nnodes, tree.nnodes - 1))
    for node in tree:
        cursor = node
        while cursor.up is not None:
            incidence[node.idx, cursor.idx] = 1
            cursor = cursor.up
    return (incidence * [node.dist for node in tree[:-1]]) @ incidence.T


def errors(tree, names, scale=0.04):
    """Unequal, cross-trait-correlated errors with deliberately shuffled labels."""
    return {
        node.name: pd.DataFrame(
            scale * (1 + node.idx) * np.array([[1.0, 0.35], [0.35, 2.0]]),
            index=names,
            columns=names,
        ).iloc[::-1, ::-1]
        for node in reversed(tree[: tree.ntips])
    }


@pytest.mark.parametrize("root", [None, [0.3, -0.2]])
def test_error_fit_matches_dense_joint_optimization(root):
    """A separately optimized full Gaussian density matches means, R and ML."""
    tree, data = example()
    error = errors(tree, data.columns, 0.004)
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, root_states=root, error_cov=error, nstarts=2, seed=22
    )
    kernel = path_covariance(tree)[: tree.ntips, : tree.ntips]
    error_matrix = block_diag(
        *[error[name].loc[data.columns, data.columns].to_numpy() for name in data.index]
    )

    def unpack(vector):
        mean = vector[:2] if root is None else np.asarray(root)
        v = vector[2:] if root is None else vector
        lower = np.array([[np.exp(v[0]), 0.0], [v[1], np.exp(v[2])]])
        return mean, lower @ lower.T

    def objective(vector):
        mean, diffusion = unpack(vector)
        return -multivariate_normal.logpdf(
            data.to_numpy().ravel(),
            mean=np.tile(mean, len(data)),
            cov=np.kron(kernel, diffusion) + error_matrix,
        )

    ref = minimize(
        objective,
        np.zeros(5 if root is None else 3),
        method="BFGS",
        options={"gtol": 1e-7},
    )
    mean, diffusion = unpack(ref.x)
    assert fit.converged
    assert fit.log_likelihood == pytest.approx(-ref.fun, abs=1e-8)
    np.testing.assert_allclose(fit.root_states, mean, atol=3e-5, rtol=0)
    np.testing.assert_allclose(fit.R, diffusion, atol=3e-5, rtol=0)
    assert fit.nparams == (5 if root is None else 3)
    assert not fit.boundary
    assert set(fit.optimizer_starts.start) == {
        0,
        1,
        "cholesky[0]=0",
        "cholesky[1]=0",
        "zero diffusion",
    }


def test_known_error_conditioning_matches_independent_dense_reference():
    """Joint uncertainty and cross-trait borrowing agree with full conditioning."""
    tree, data = example()
    error = errors(tree, data.columns)
    model = MultivariateGaussianModel(
        tree, data, "BM", error, None, "scalar", (0.0, 20.0)
    )
    diffusion, root = np.array([[1.2, 0.5], [0.5, 0.8]]), np.array([0.3, -0.2])
    means, blocks = model.condition(diffusion, root)
    covariance = np.kron(path_covariance(tree), diffusion)
    observed = covariance[:10, :10] + block_diag(
        *[error[name].loc[data.columns, data.columns] for name in data.index]
    )
    expected_mean = np.tile(root, tree.nnodes) + covariance[:, :10] @ np.linalg.solve(
        observed, (data.to_numpy() - root).ravel()
    )
    expected_cov = covariance - covariance[:, :10] @ np.linalg.solve(
        observed, covariance[:10]
    )
    np.testing.assert_allclose(means, expected_mean.reshape(-1, 2), atol=1e-13)
    for index in range(tree.nnodes):
        np.testing.assert_allclose(
            blocks[index],
            expected_cov[2 * index : 2 * index + 2, 2 * index : 2 * index + 2],
            atol=1e-13,
        )
    np.testing.assert_array_equal(blocks[-1], 0)
    assert (np.diagonal(blocks[:5], axis1=1, axis2=2) > 0).all()
    other_means, _ = model.condition(np.diag(np.diag(diffusion)), root)
    assert not np.allclose(other_means[5], means[5])


def test_zero_diffusion_is_an_explicit_valid_boundary_with_known_error():
    """Known variance makes a constant-trait density proper without added jitter."""
    tree, data = example()
    data.loc[:, :] = [2.0, -3.0]
    error = errors(tree, data.columns, 1.0)
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, error_cov=error, nstarts=1, seed=5
    )
    expected = sum(
        multivariate_normal.logpdf([0, 0], cov=block.to_numpy())
        for block in error.values()
    )
    assert fit.converged and fit.boundary and fit.diffusion_rank == 0
    np.testing.assert_array_equal(fit.R, 0)
    assert fit.correlation.isna().all().all()
    assert fit.log_likelihood == pytest.approx(expected, abs=1e-12)
    assert fit.nparams == 5
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, error_cov=error, model_fit=fit
    )
    np.testing.assert_allclose(
        result["data"].iloc[:, [0, 2]], np.tile([2, -3], (tree.nnodes, 1))
    )
    np.testing.assert_array_equal(result["data"].iloc[:, [1, 3]], 0)


def test_one_trait_error_reduction_to_existing_scalar_api():
    """Error matrices are variances; the existing scalar API accepts their SDs."""
    tree, data = example()
    data = data.iloc[:, :1]
    stderr = pd.Series([0.1, 0.4, 0.2, 0.3, 0.15], index=data.index)
    error = {name: [[value**2]] for name, value in stderr.items()}
    fit = tree.pcm.fit_multivariate_continuous_ml(data, error_cov=error, nstarts=1)
    scalar = tree.pcm.fit_continuous_regime_ml(
        data.iloc[:, 0],
        pd.Series("one", index=range(tree.nnodes)),
        model="BM",
        y_stderr=stderr,
        nstarts=1,
    )
    assert fit.log_likelihood == pytest.approx(scalar.log_likelihood, abs=1e-8)
    assert fit.R.iloc[0, 0] == pytest.approx(
        scalar.parameter_table.sigma2.iloc[0], abs=1e-5
    )
    assert fit.root_states.iloc[0] == pytest.approx(scalar.root_state, abs=1e-5)


def test_alignment_trait_order_reuse_inplace_and_simulator_pairing():
    """Public output preserves named axes, exact tips/root and the simulation API."""
    tree, data = example()
    fit = tree.pcm.fit_multivariate_continuous_ml(data)
    shuffled = data.iloc[::-1]
    repeated = toytree.pcm.fit_multivariate_continuous_ml(tree, shuffled)
    assert repeated.data_fingerprint == fit.data_fingerprint
    np.testing.assert_array_equal(repeated.R, fit.R)
    permuted = tree.pcm.fit_multivariate_continuous_ml(data.iloc[:, ::-1])
    np.testing.assert_allclose(
        permuted.R.loc[data.columns, data.columns], fit.R, atol=1e-13
    )
    assert permuted.log_likelihood == pytest.approx(fit.log_likelihood, abs=1e-12)
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        shuffled, model_fit=fit, inplace=True
    )
    assert result["model_fit"] is fit
    np.testing.assert_allclose(result["data"].iloc[:5, [0, 2]], data, atol=0)
    assert result["data"].iloc[:5, [1, 3]].eq(0).all().all()
    for name in result["data"]:
        np.testing.assert_array_equal(tree.get_node_data(name), result["data"][name])
    for covariance in result["node_covariance"].values():
        assert list(covariance.index) == list(data.columns) == list(covariance.columns)
    simulated = tree.pcm.simulate_multivariate_continuous_trait(
        params=fit.simulation_params,
        root_states=fit.root_states,
        names=fit.trait_names,
        tips_only=True,
        seed=12,
    )
    assert simulated.shape == data.shape
    for name in data:
        tree.set_node_data(name, data[name], inplace=True)
    features_fit = tree.pcm.fit_multivariate_continuous_ml(list(data.columns))
    np.testing.assert_array_equal(features_fit.R, fit.R)


def test_error_and_branch_trait_unit_changes():
    """Likelihood Jacobians and error covariance transform with trait units."""
    tree, data = example()
    error = errors(tree, data.columns, 0.004)
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, error_cov=error, nstarts=1, seed=2
    )
    units = np.array([1e-6, 1e7])
    scaled_error = {
        name: block.loc[data.columns, data.columns].to_numpy()
        * units[:, None]
        * units[None, :]
        for name, block in error.items()
    }
    scaled = tree.pcm.fit_multivariate_continuous_ml(
        data * units, error_cov=scaled_error, nstarts=1, seed=2
    )
    np.testing.assert_allclose(
        scaled.R / units[:, None] / units[None, :], fit.R, atol=1e-5
    )
    assert scaled.log_likelihood == pytest.approx(
        fit.log_likelihood - tree.ntips * np.log(units).sum(), abs=1e-8
    )
    tree2 = tree.copy()
    for node in tree2[:-1]:
        node._dist *= 1e4
    tree2._update()
    temporal = tree2.pcm.fit_multivariate_continuous_ml(
        data, error_cov=error, nstarts=1, seed=2
    )
    np.testing.assert_allclose(temporal.R * 1e4, fit.R, atol=1e-5)
    assert temporal.log_likelihood == pytest.approx(fit.log_likelihood, abs=1e-8)


@pytest.mark.parametrize(
    "alter, message",
    [
        (lambda frame: frame.to_numpy(), "DataFrame"),
        (lambda frame: frame.rename(index={"a": "b"}), "duplicate"),
        (lambda frame: pd.concat([frame, frame.iloc[:1].set_axis([0])]), "same node"),
        (lambda frame: frame.iloc[:-1], "Complete"),
        (lambda frame: frame.rename(columns={"length": "mass"}), "unique"),
        (lambda frame: frame.rename(columns={"length": 0}), "name"),
        (
            lambda frame: pd.concat(
                [frame, pd.DataFrame([[0.0, 1.0]], index=[7], columns=frame.columns)]
            ),
            "tip-only",
        ),
        (lambda frame: frame.assign(length=np.inf), "finite"),
    ],
)
def test_invalid_observations_raise_explicit_errors(alter, message):
    """Ambiguous identities and unsupported evidence never silently disappear."""
    tree, data = example()
    with pytest.raises(ToytreeError, match=message):
        tree.pcm.fit_multivariate_continuous_ml(alter(data))


@pytest.mark.parametrize(
    "option, message",
    [
        ({"selection": "diagonal"}, "OU-only"),
        ({"bounds_alpha": (1.0, 2.0)}, "OU-only"),
        ({"bounds_alpha": (2.0, 1.0)}, "bounds"),
        ({"nstarts": True}, "nstarts"),
        ({"max_iter": 0}, "max_iter"),
        ({"root_states": [1.0]}, "root_states"),
        ({"root_states": {"mass": 1.0, "other": 2.0}}, "root_states"),
    ],
)
def test_invalid_configuration(option, message):
    """Analytic fits validate controls too."""
    tree, data = example()
    with pytest.raises(ToytreeError, match=message):
        tree.pcm.fit_multivariate_continuous_ml(data, **option)


@pytest.mark.parametrize(
    "case, message",
    [
        ("missing", "every tip"),
        ("alias", "same node"),
        ("asymmetric", "symmetric"),
        ("indefinite", "semidefinite"),
        ("tiny_indefinite", "semidefinite"),
        ("zero_cross", "zero variance"),
        ("wrong_traits", "axes"),
    ],
)
def test_invalid_error_covariance(case, message):
    """PSD validation is scale-aware and preserves explicit identity contracts."""
    tree, data = example()
    error = errors(tree, data.columns)
    if case == "missing":
        error.pop("a")
    elif case == "alias":
        error[0] = error["a"]
    elif case == "asymmetric":
        error["a"] = [[1, 0.1], [0.2, 1]]
    elif case in {"indefinite", "tiny_indefinite"}:
        error["a"] = np.array([[1, 2], [2, 1]]) * (
            1e-30 if case.startswith("tiny") else 1
        )
    elif case == "zero_cross":
        error["a"] = [[0, 1e-30], [1e-30, 1]]
    else:
        error["a"] = error["a"].rename(columns={"mass": "other"})
    with pytest.raises(ToytreeError, match=message):
        tree.pcm.fit_multivariate_continuous_ml(data, error_cov=error)


def test_reuse_fingerprint_rejects_changes_and_defers_fixed_root():
    """Fit reuse needs the same evidence and ignores only default-valued options."""
    tree, data = example()
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data, root_states={"mass": -0.2, "length": 0.3}
    )
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, model_fit=fit
    )
    np.testing.assert_array_equal(result["data"].iloc[-1, [0, 2]], [0.3, -0.2])
    for changed in [data.iloc[:, ::-1], data + 0.1]:
        with pytest.raises(ToytreeError, match="do not match"):
            tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
                changed, model_fit=fit
            )
    with pytest.raises(ToytreeError, match="conflicts"):
        tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
            data, root_states=[0.0, 0.0], model_fit=fit
        )
    with pytest.raises(ToytreeError, match="do not match"):
        tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
            data, error_cov=errors(tree, data.columns), model_fit=fit
        )
    tree[0]._dist *= 2
    with pytest.raises(ToytreeError, match="do not match"):
        tree.pcm.infer_ancestral_states_multivariate_continuous_ml(data, model_fit=fit)


def test_zero_branches_are_resolved_only_by_actual_known_error():
    """Error makes duplicate zero-path observations proper; zeros are never altered."""
    tree = toytree.tree("((a:0,b:0):1,c:1,d:1);")
    data = pd.DataFrame(
        [[0.1], [0.2], [1.1], [-0.5]], index=tree.get_tip_labels(), columns=["X"]
    )
    with pytest.raises(ToytreeError, match="No diagonal jitter"):
        tree.pcm.fit_multivariate_continuous_ml(data)
    error = {name: [[0.01]] for name in data.index}
    fit = tree.pcm.fit_multivariate_continuous_ml(data, error_cov=error, nstarts=1)
    assert fit.converged and np.isfinite(fit.log_likelihood)
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, error_cov=error, model_fit=fit
    )
    np.testing.assert_allclose(
        result["data"].iloc[0], result["data"].iloc[1], atol=1e-13
    )
    assert tree[0].dist == tree[1].dist == 0


def test_mixed_exact_and_noisy_tips_preserve_exact_constraints():
    """Singular diffusion faces cannot explain an exact multivariate observation."""
    tree, data = example()
    error = errors(tree, data.columns, 0.004)
    for name in ["a", "b", "c"]:
        error[name] = np.zeros((2, 2))
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        fit = tree.pcm.fit_multivariate_continuous_ml(data, error_cov=error, nstarts=1)
    assert fit.converged
    faces = fit.optimizer_starts[
        fit.optimizer_starts.start.map(lambda value: isinstance(value, str))
    ]
    assert not faces.converged.any()
    assert not np.isfinite(faces.log_likelihood).any()
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        data, error_cov=error, model_fit=fit
    )
    np.testing.assert_array_equal(result["data"].iloc[0, [0, 2]], data.iloc[0])
    np.testing.assert_array_equal(result["node_covariance"][0], 0)
    assert result["data"].iloc[3, [1, 3]].gt(0).all()


@pytest.mark.parametrize("target", ["data", "root", "error"])
def test_complex_input_is_rejected_without_discarding_imaginary_values(target):
    """Finite complex numbers are not silently cast to continuous real traits."""
    tree, data = example()
    options = {}
    if target == "data":
        data = data.astype(complex) + 1j
    elif target == "root":
        options["root_states"] = [1 + 2j, 0.0]
    else:
        error = errors(tree, data.columns)
        error["a"] = np.eye(2, dtype=complex) * (1 + 1j)
        options["error_cov"] = error
    with pytest.raises(ToytreeError, match="real"):
        tree.pcm.fit_multivariate_continuous_ml(data, **options)


@pytest.mark.parametrize(
    "model, root", [("BM", None), ("BM", [0.3, -0.2]), ("OU", None)]
)
def test_one_exact_tip_and_other_positive_errors_expose_unbounded_likelihood(
    model, root
):
    """A collapsing trait direction is not disguised as a finite covariance fit."""
    tree, data = example()
    error = errors(tree, data.columns)
    error["a"] = np.zeros((2, 2))
    with pytest.raises(ToytreeError, match="likelihood is unbounded"):
        tree.pcm.fit_multivariate_continuous_ml(
            data, model, error_cov=error, root_states=root
        )
