"""Independent dense references for edgewise Gaussian transitions."""

import numpy as np
import pytest
from scipy.stats import multivariate_normal

import toytree
from toytree.pcm.src.continuous._gaussian_tree import (
    ScalarGaussianTree,
    condition_gaussian,
    profile_gaussian_mean,
)
from toytree.utils import ToytreeError


@pytest.mark.parametrize(
    "newick",
    [
        "((a:.1,b:.2):.4,c:.8);",
        "(a:.2,b:.4,c:.8);",
        "((a:0,b:.4):0,c:.8);",
    ],
)
def test_edge_moments_by_structural_equations(newick):
    """Invert linear edge equations independently of the production path weights."""
    tree = toytree.tree(newick)
    n = tree.nnodes
    a = np.exp(-np.arange(n) * 0.1)
    v = np.array([node.dist * (1 + node.idx) for node in tree])
    v[-1] = 0
    equations = np.eye(n)
    for node in tree[:-1]:
        equations[node.idx, node.up.idx] = -a[node.idx]
    transfer = np.linalg.inv(equations)
    covariance = transfer @ np.diag(v) @ transfer.T
    engine = ScalarGaussianTree(tree)
    np.testing.assert_allclose(
        engine.covariance(a, v, list(range(n))), covariance, atol=1e-12
    )
    np.testing.assert_allclose(
        engine.covariance(a, v, list(range(tree.ntips))),
        covariance[: tree.ntips, : tree.ntips],
        atol=1e-12,
    )
    edge = np.column_stack([np.arange(n) * 0.2, np.ones(n) * 0.3])
    root = np.array([1.0, 0.0])
    edge[-1] = root
    design, offset = engine.mean_design(a, edge, root, root_offset=0.4)
    np.testing.assert_allclose(design, transfer @ edge, atol=1e-12)
    np.testing.assert_allclose(offset, transfer[:, -1] * 0.4, atol=1e-12)


def test_profile_and_conditioning_match_dense_gaussian():
    """Check fitted linear means, density and noisy conditional moments."""
    tree = toytree.tree("((a:.1,b:.2):.4,c:.8);")
    a = np.full(tree.nnodes, 0.8)
    v = np.array([0.2, 0.3, 0.4, 0.1, 0.0])
    engine = ScalarGaussianTree(tree)
    cov = engine.covariance(a, v, list(range(tree.nnodes)))
    error = np.array([0.1, 0.2, 0.3])
    C = cov[:3, :3] + np.diag(error**2)
    x = np.ones((3, 1))
    y = np.array([0.2, -0.3, 1.0])
    beta = np.linalg.solve(x.T @ np.linalg.solve(C, x), x.T @ np.linalg.solve(C, y))
    fit = profile_gaussian_mean(y, C, x, np.zeros(3))
    np.testing.assert_allclose(fit["coefficient"], beta)
    assert fit["log_likelihood"] == pytest.approx(
        multivariate_normal.logpdf(y, mean=x @ beta, cov=C)
    )
    mean = np.full(tree.nnodes, beta[0])
    expected_mean = mean + cov[:, :3] @ np.linalg.solve(C, y - mean[:3])
    expected_var = np.diag(cov - cov[:, :3] @ np.linalg.solve(C, cov[:3]))
    actual_mean, actual_var = condition_gaussian(y, mean, cov, error, 3)
    np.testing.assert_allclose(actual_mean, expected_mean, atol=1e-12)
    np.testing.assert_allclose(actual_var, expected_var, atol=1e-12)
    assert np.all(actual_var[:3] > 0) and actual_var[-1] == 0


def test_singular_covariance_and_rank_deficient_means_are_errors():
    """Neither covariance nor redundant mean columns receive hidden regularization."""
    with pytest.raises(ToytreeError, match="Singular"):
        profile_gaussian_mean(
            np.arange(3.0), np.ones((3, 3)), np.ones((3, 1)), np.zeros(3)
        )
    with pytest.raises(ToytreeError, match="rank deficient"):
        profile_gaussian_mean(np.arange(3.0), np.eye(3), np.ones((3, 2)), np.zeros(3))


def test_zero_and_tiny_design_columns():
    """Zero columns are inactive; small nonzero near-BM columns retain their meaning."""
    design = np.column_stack([np.ones(4), np.arange(4) * 1e-20, np.zeros(4)])
    y = np.array([0.1, 1.2, 2.1, 3.3])
    fit = profile_gaussian_mean(y, np.eye(4), design, np.zeros(4))
    np.testing.assert_array_equal(fit["active"], [True, True, False])
    assert fit["rank"] == 2
    np.testing.assert_allclose(
        fit["mean"],
        np.column_stack([np.ones(4), np.arange(4)])
        @ np.linalg.lstsq(np.column_stack([np.ones(4), np.arange(4)]), y, rcond=None)[
            0
        ],
    )
