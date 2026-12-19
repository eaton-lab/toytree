"""Threshold tree geometry, exact support, priors and latent Gaussian density."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import multivariate_normal, norm

import toytree
from toytree.pcm.src.threshold._threshold_model import (
    ThresholdTreeModel,
    cuts_from_log_gaps,
    resolve_priors,
)
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
path_covariance = load_snapshot('validation.pcm_inference.references').path_covariance


@pytest.fixture
def tree():
    """Provide an asymmetric positive-edge tree for covariance checks."""
    return toytree.tree("((a:0.3,b:0.5):0.7,c:1.0);")


@pytest.mark.parametrize("fixed_root", [None, 0.3])
def test_local_conditionals_and_joint_density_match_dense_gaussian(tree, fixed_root):
    """Independent path covariance gives the complete Gaussian precision matrix."""
    missing = pd.Series(np.nan, index=range(tree.nnodes), name="X")
    model = ThresholdTreeModel(tree, missing, 2, root_state=fixed_root)
    values = np.array([0.4, -0.6, 0.7, -0.2, 0.3])
    covariance = path_covariance(tree, all_nodes=True)
    mean = np.zeros(tree.nnodes)
    if fixed_root is None:
        covariance += 4.0
        active = np.arange(tree.nnodes)
    else:
        active = np.arange(tree.nnodes - 1)
        covariance = covariance[:-1, :-1]
        mean[:] = fixed_root
    precision = np.linalg.inv(covariance)
    delta = values[active] - mean[active]
    expected = values[active] - (precision @ delta) / np.diag(precision)
    np.testing.assert_allclose(
        model.conditional_means(values)[active], expected, atol=1e-13
    )
    np.testing.assert_allclose(
        model.conditional_sd[active] ** 2, 1 / np.diag(precision), atol=1e-13
    )
    reference = multivariate_normal.logpdf(
        values[active], mean=mean[active], cov=covariance
    )
    assert model.joint_log_density(values, np.array([])) == pytest.approx(
        reference, abs=1e-12
    )
    for color in model.colors:
        assert not any(model.parent[group] in color for group in color)


def test_free_gap_density_uses_log_gap_coordinates(tree):
    """The prior is Normal on log gaps, with no extra change-of-variable term."""
    missing = pd.Series(np.nan, index=range(tree.nnodes))
    model = ThresholdTreeModel(
        tree, missing, 4, priors={"log_gap_mean": [0.1, -0.2], "log_gap_sd": [0.8, 1.4]}
    )
    values = np.zeros(tree.nnodes)
    logs = np.array([0.3, -0.4])
    normal_density = multivariate_normal.logpdf(
        values, cov=path_covariance(tree, all_nodes=True) + 4.0
    )
    reference = normal_density + norm.logpdf(logs, [0.1, -0.2], [0.8, 1.4]).sum()
    assert model.joint_log_density(values, logs) == pytest.approx(reference, abs=1e-12)
    np.testing.assert_allclose(
        cuts_from_log_gaps(logs), [0.0, np.exp(0.3), np.exp(0.3) + np.exp(-0.4)]
    )


def test_zero_edge_groups_preserve_observation_constraints_and_subtrees():
    """Contraction preserves all identities and only removes exactly zero edges."""
    tree = toytree.tree("((a:0,b:0.00000000000001):0,c:1);")
    data = pd.Series([1, 1], index=["a", tree.treenode.idx], name="X")
    model = ThresholdTreeModel(tree, data, 2)
    assert model.ngroups == 3
    assert model.node_groups[0] == model.root
    assert model.edge_time.min() == 1e-14
    assert model.nobs == 2 and model.nobserved_groups == 1
    assert set(model.subtree(model.root)) == set(range(model.ngroups))
    lower, upper = model.intervals(np.array([0.0]))
    assert lower[model.root] == 0 and np.isposinf(upper[model.root])
    for group in range(model.ngroups):
        descendants = set(model.subtree(group))
        assert group in descendants
        assert all(
            child in descendants for g in descendants for child in model.children[g]
        )
    with pytest.raises(ToytreeError, match="Zero-length"):
        ThresholdTreeModel(tree, pd.Series([0, 1], index=["a", tree.treenode.idx]), 2)


@pytest.mark.parametrize(
    "root, state, possible",
    [
        (-1.0, 0, True),
        (0.0, 0, False),
        (0.0, 1, True),
        (0.0, 2, False),
        (1.0, 2, True),
        (1.0, 0, False),
    ],
)
def test_fixed_root_free_cut_support_is_checked_before_sampling(root, state, possible):
    """A fixed root on a zero-edge observation must satisfy the anchored ordering."""
    tree = toytree.tree("(a:0,b:1);")
    data = pd.Series([state], index=["a"])
    if possible:
        ThresholdTreeModel(tree, data, 3, root_state=root)
    else:
        with pytest.raises(ToytreeError, match="Fixed root"):
            ThresholdTreeModel(tree, data, 3, root_state=root)


def test_fixed_cut_support_and_point_equalities(tree):
    """The interval convention is shared by observed roots and latent density."""
    data = pd.Series([1], index=[tree.treenode.idx])
    model = ThresholdTreeModel(tree, data, 3, thresholds=[0, 1], root_state=0.0)
    assert np.isfinite(model.joint_log_density(np.zeros(tree.nnodes), np.array([])))
    with pytest.raises(ToytreeError, match="Fixed root"):
        ThresholdTreeModel(tree, data, 3, thresholds=[0, 1], root_state=1.0)


def test_identity_order_missingness_and_fingerprint(tree):
    """Explicit order and aliases survive row reordering and pandas float promotion."""
    data = pd.Series([1.0, np.nan, 0.0], index=["a", "b", "c"], name="X")
    model = ThresholdTreeModel(tree, data, 2, state_labels=[1, 0])
    np.testing.assert_array_equal(model.node_states[:3], [0, -1, 1])
    assert (
        ThresholdTreeModel(tree, data.iloc[::-1], 2, state_labels=[1, 0]).fingerprint
        == model.fingerprint
    )
    assert (
        ThresholdTreeModel(tree, data.to_frame(), 2, state_labels=[1, 0]).fingerprint
        == model.fingerprint
    )
    stored = tree.set_node_data("X", data)
    assert (
        ThresholdTreeModel(stored, "X", 2, state_labels=[1, 0]).fingerprint
        == model.fingerprint
    )
    changed = data.copy()
    changed.loc["a"] = 0
    assert (
        ThresholdTreeModel(tree, changed, 2, state_labels=[1, 0]).fingerprint
        != model.fingerprint
    )
    with pytest.raises(ToytreeError, match="same node"):
        ThresholdTreeModel(tree, pd.Series([0, 1], index=["a", 0]), 2)
    with pytest.raises(ToytreeError, match="unique"):
        ThresholdTreeModel(tree, pd.Series([0, 1], index=["a", "a"]), 2)
    with pytest.raises(ToytreeError, match="Unknown"):
        ThresholdTreeModel(tree, "nonexistent", 2)
    with pytest.raises(ToytreeError, match="state_labels"):
        ThresholdTreeModel(tree, pd.Series(["large"], index=["a"]), 2)
    named = ThresholdTreeModel(
        tree, pd.Series(["large"], index=["a"]), 2, state_labels=["large", "small"]
    )
    assert named.node_states[0] == 0


@pytest.mark.parametrize(
    "priors",
    [
        {"root_sd": 0},
        {"root_sd": True},
        {"root_mean": np.inf},
        {"root_sd": 1e200},
        {"log_gap_sd": -1},
        {"log_gap_mean": True},
        {"log_gap_sd": [1, 0]},
        {"log_gap_mean": [0]},
        {"log_gap_mean": [0, np.nan]},
        {"other": 1},
        [],
    ],
)
def test_proper_prior_schema_rejects_invalid_values(priors):
    """Reject improper, nonnumeric and incorrectly dimensioned priors."""
    with pytest.raises(ToytreeError):
        resolve_priors(priors, 4)


@pytest.mark.parametrize("scale", [1e-200, 1e-12, 1e12, 1e200])
def test_unit_transformation_preserves_conditionals_without_clamping(tree, scale):
    """Local normalization avoids overflowing reciprocal branch precisions."""
    missing = pd.Series(np.nan, index=range(tree.nnodes))
    base = ThresholdTreeModel(tree, missing, 3, thresholds=[0, 1])
    values = np.array([0.4, -0.6, 0.7, -0.2, 0.3])
    for node in tree[:-1]:
        node._dist *= scale
    transformed = ThresholdTreeModel(
        tree,
        missing,
        3,
        thresholds=[0, np.sqrt(scale)],
        priors={"root_sd": 2 * np.sqrt(scale)},
    )
    np.testing.assert_allclose(
        transformed.conditional_means(values * np.sqrt(scale)) / np.sqrt(scale),
        base.conditional_means(values),
        rtol=1e-12,
        atol=1e-13,
    )
    np.testing.assert_allclose(
        transformed.conditional_sd / np.sqrt(scale), base.conditional_sd, rtol=1e-12
    )
    expected = base.joint_log_density(
        values, np.array([])
    ) - 0.5 * tree.nnodes * np.log(scale)
    assert transformed.joint_log_density(
        values * np.sqrt(scale), np.array([])
    ) == pytest.approx(expected, abs=1e-11)
