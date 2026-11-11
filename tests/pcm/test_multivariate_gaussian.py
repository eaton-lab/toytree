"""Independent dense references for multivariate Brownian inference."""

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize
from scipy.stats import multivariate_normal

import toytree
from toytree.pcm.src.continuous._multivariate_gaussian import (
    GaussianTreeGeometry,
    brownian_log_likelihood,
    condition_brownian,
    profile_brownian,
)
from toytree.utils import ToytreeError


def example():
    """Supply a non-ultrametric polytomy and genuinely two-dimensional traits."""
    tree = toytree.tree("((a:0.1,b:0.5):0.7,(c:0.2,d:0.3):0.4,e:0.8);")
    y = np.array([[0.2, -0.4], [1.5, 0.1], [-0.8, 1.2], [0.4, 0.8], [1.1, -0.9]])
    return tree, y


def independent_path_covariance(tree):
    """Build all-node covariance from explicit edge incidence for tests only."""
    incidence = np.zeros((tree.nnodes, tree.nnodes - 1))
    for node in tree:
        cursor = node
        while cursor.up is not None:
            incidence[node.idx, cursor.idx] = 1
            cursor = cursor.up
    lengths = np.array([node.dist for node in tree[:-1]])
    return (incidence * lengths) @ incidence.T


@pytest.mark.parametrize("zero_edge", [False, True])
def test_geometry_blocks_match_independent_edge_incidence(zero_edge):
    """Shared-time blocks match a dense reference even with zero internal edges."""
    tree, _ = example()
    if zero_edge:
        tree.get_mrca_node("c", "d")._dist = 0.0
        tree._update()
    geometry = GaussianTreeGeometry(tree)
    reference = independent_path_covariance(tree)
    diffusion = np.array([[1.2, 0.3], [0.3, 0.8]])
    full = np.kron(reference, diffusion)
    np.testing.assert_allclose(geometry.kernel, reference[:5, :5], atol=1e-14)
    np.testing.assert_allclose(
        geometry.brownian_tip_covariance(diffusion), full[:10, :10]
    )
    for index in range(tree.nnodes):
        covariance, cross = geometry.brownian_node_blocks(diffusion, index)
        target = slice(2 * index, 2 * index + 2)
        np.testing.assert_allclose(covariance, full[target, target], atol=1e-14)
        np.testing.assert_allclose(cross, full[target, :10], atol=1e-14)


@pytest.mark.parametrize("root", [None, np.array([0.3, -0.2])])
def test_profile_matches_independent_joint_dense_optimization(root):
    """A generic dense Gaussian optimizer agrees with the analytic ML profile."""
    tree, y = example()
    kernel = independent_path_covariance(tree)[:5, :5]
    fit = profile_brownian(y, kernel, root)

    def unpack(parameters):
        mean = parameters[:2] if root is None else root
        values = parameters[2:] if root is None else parameters
        lower = np.array([[np.exp(values[0]), 0], [values[1], np.exp(values[2])]])
        return mean, lower @ lower.T

    def objective(parameters):
        mean, diffusion = unpack(parameters)
        return -multivariate_normal.logpdf(
            y.ravel(), mean=np.tile(mean, 5), cov=np.kron(kernel, diffusion)
        )

    start = np.zeros(5 if root is None else 3)
    reference = minimize(objective, start, method="BFGS", options={"gtol": 1e-8})
    mean, diffusion = unpack(reference.x)
    assert fit["log_likelihood"] == pytest.approx(-reference.fun, abs=1e-8, rel=0)
    np.testing.assert_allclose(fit["root"], mean, atol=2e-6, rtol=0)
    np.testing.assert_allclose(fit["diffusion"], diffusion, atol=2e-6, rtol=0)
    fixed = brownian_log_likelihood(y, kernel, fit["diffusion"], fit["root"])
    assert fixed == pytest.approx(fit["log_likelihood"], abs=1e-12, rel=0)


def test_one_trait_reduces_to_existing_bm_fit():
    """The matrix-normal divisor and likelihood match the existing scalar BM API."""
    tree, y = example()
    fit = profile_brownian(y[:, :1], GaussianTreeGeometry(tree).kernel)
    reference = tree.pcm.fit_continuous_ml(pd.Series(y[:, 0]), model="BM")
    assert fit["root"][0] == pytest.approx(reference.mu, abs=1e-10, rel=0)
    assert fit["diffusion"][0, 0] == pytest.approx(reference.sigma2, abs=1e-10, rel=0)
    assert fit["log_likelihood"] == pytest.approx(
        reference.log_likelihood, abs=1e-10, rel=0
    )


def test_unit_changes_preserve_fits_and_apply_the_likelihood_jacobian():
    """Trait rescaling and branch rescaling have different likelihood effects."""
    tree, y = example()
    kernel = GaussianTreeGeometry(tree).kernel
    fitted = profile_brownian(y, kernel)
    units = np.array([1e-7, 1e8])
    traits = profile_brownian(y * units, kernel)
    np.testing.assert_allclose(traits["root"] / units, fitted["root"], atol=1e-13)
    np.testing.assert_allclose(
        traits["diffusion"] / units[:, None] / units[None, :],
        fitted["diffusion"],
        atol=1e-13,
    )
    assert traits["log_likelihood"] == pytest.approx(
        fitted["log_likelihood"] - len(y) * np.log(units).sum(), abs=1e-12, rel=0
    )
    branches = profile_brownian(y, kernel * 1e6)
    np.testing.assert_allclose(
        branches["diffusion"] * 1e6, fitted["diffusion"], atol=1e-13
    )
    assert branches["log_likelihood"] == pytest.approx(
        fitted["log_likelihood"], abs=1e-12, rel=0
    )


def test_rank_diagnostic_respects_the_fixed_root_and_trait_units():
    """An affine trait relation is singular for a free mean, not every fixed root."""
    tree, _ = example()
    x = np.arange(5.0)
    y = np.column_stack([x, 3 * x + 2])
    kernel = GaussianTreeGeometry(tree).kernel
    for scales in [np.ones(2), np.array([1e8, 1e-7])]:
        with pytest.raises(ToytreeError, match="rank deficient"):
            profile_brownian(y * scales, kernel)
    fixed = profile_brownian(y, kernel, root=[0, 0])
    assert fixed["residual_rank"] == 2
    assert fixed["mean_rank"] == 0
    with pytest.raises(ToytreeError, match="rank deficient"):
        profile_brownian(np.ones((5, 2)), kernel)


def test_conditioning_matches_dense_blocks_and_retains_joint_uncertainty():
    """Dense conditioning verifies means, cross-trait covariances and fixed nodes."""
    tree, y = example()
    geometry = GaussianTreeGeometry(tree)
    diffusion = np.array([[1.2, 0.3], [0.3, 0.8]])
    root = np.array([0.3, -0.2])
    covariance = np.kron(independent_path_covariance(tree), diffusion)
    observed = covariance[:10, :10]
    dense_mean = np.tile(root, tree.nnodes) + covariance[:, :10] @ np.linalg.solve(
        observed, (y - root).ravel()
    )
    dense_covariance = covariance - covariance[:, :10] @ np.linalg.solve(
        observed, covariance[:10]
    )
    means, blocks = condition_brownian(y, geometry, diffusion, root)
    np.testing.assert_allclose(means, dense_mean.reshape(-1, 2), atol=1e-13)
    for index in range(tree.nnodes):
        target = slice(2 * index, 2 * index + 2)
        np.testing.assert_allclose(
            blocks[index], dense_covariance[target, target], atol=1e-13
        )
    np.testing.assert_array_equal(means[:5], y)
    np.testing.assert_array_equal(blocks[:5], 0)
    np.testing.assert_array_equal(blocks[-1], 0)
    alternative = np.array([[1.2, -0.4], [-0.4, 0.8]])
    other_means, other_blocks = condition_brownian(y, geometry, alternative, root)
    np.testing.assert_array_equal(other_means, means)
    assert not np.allclose(other_blocks[5], blocks[5])


def test_zero_covariance_and_negative_edges_produce_actionable_errors():
    """Zero durations remain exact; neither singularity nor negatives are repaired."""
    tree = toytree.tree("((a:0,b:0):1,c:1);")
    kernel = GaussianTreeGeometry(tree).kernel
    with pytest.raises(ToytreeError, match="No diagonal jitter"):
        profile_brownian(np.array([[1.0, 2], [1.0, 2], [2.0, 0]]), kernel)
    tree[0]._dist = -0.1
    with pytest.raises(ToytreeError, match="non-negative|nonnegative"):
        GaussianTreeGeometry(tree)
