#!/usr/bin/env python

"""Tests for PGLS response simulation under Patsy formulas."""

import numpy as np
import pandas as pd
import pytest
from patsy import dmatrix

from toytree.pcm.src.simulation._regression_sim_shared import (
    prepare_lambda_tree,
    simulate_phylogenetic_residual,
)
from toytree.utils import ToytreeError


@pytest.fixture
def tree(make_unittree):
    """Create a reproducible test tree."""
    return make_unittree(ntips=18, treeheight=1.0, seed=123)


@pytest.fixture
def tips(tree, tip_labels):
    """Return tip labels in tree order."""
    return tip_labels(tree)


@pytest.fixture
def data(tree, tips):
    """Create reproducible predictor data aligned to tree tips."""
    rng = np.random.default_rng(12)
    return pd.DataFrame(
        {
            "x1": rng.normal(0, 1, tree.ntips),
            "group": rng.choice(["A", "B"], tree.ntips),
        },
        index=tips,
    )


def test_returns_series_named_by_response(tree, data):
    """Return a named response series aligned to retained tips."""
    out = tree.pcm.simulate_pgls_trait(
        formula="y ~ x1",
        betas={"Intercept": 0.5, "x1": 1.0},
        data=data,
        seed=1,
    )
    assert isinstance(out, pd.Series)
    assert out.name == "y"
    assert out.shape[0] == tree.ntips


def test_invalid_lambda_raises(tree, data):
    """Reject lambda values outside tree-specific valid bounds."""
    upper = tree.mod.edges_scale_to_root_height(1.0).treenode.height
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_pgls_trait(
            formula="y ~ x1",
            betas={"Intercept": 0.0, "x1": 1.0},
            lambda_=upper + 10,
            data=data,
            seed=1,
        )


def test_beta_key_matching_required(tree, data):
    """Require exact beta key match to Patsy design columns."""
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_pgls_trait(
            formula="y ~ x1",
            betas={"Intercept": 0.0},
            data=data,
            seed=2,
        )
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_pgls_trait(
            formula="y ~ x1",
            betas={"Intercept": 0.0, "x1": 1.0, "extra": 5.0},
            data=data,
            seed=2,
        )


def test_categorical_design_columns_supported(tree, data):
    """Support Patsy categorical coding in predictor design."""
    out = tree.pcm.simulate_pgls_trait(
        formula="y ~ x1 + C(group)",
        betas={"Intercept": 1.0, "x1": 2.0, "C(group)[T.B]": -0.5},
        data=data,
        seed=3,
    )
    assert isinstance(out, pd.Series)
    assert out.shape[0] == tree.ntips


def test_data_overrides_tree_features(tree, data, tips):
    """Prefer `data` predictor values over overlapping tree features."""
    tree = tree.set_node_data(
        "x1",
        {i: 100.0 for i in range(tree.ntips)},
        inplace=False,
        default=np.nan,
    )
    out = tree.pcm.simulate_pgls_trait(
        formula="y ~ x1",
        betas={"Intercept": 0.0, "x1": 1.0},
        lambda_=0.0,
        sigma2=0.0,
        data=data,
        seed=4,
    )
    expected = data["x1"].astype(float)
    assert np.allclose(out.loc[tips].to_numpy(), expected.to_numpy())


def test_missing_rows_follow_patsy_drop(tree, data, tips):
    """Drop rows with missing RHS values consistently with Patsy."""
    data = data.copy()
    data.loc[tips[0], "x1"] = np.nan
    out = tree.pcm.simulate_pgls_trait(
        formula="y ~ x1 + C(group)",
        betas={"Intercept": 0.0, "x1": 1.0, "C(group)[T.B]": 0.2},
        data=data,
        seed=5,
    )
    xmat = dmatrix("x1 + C(group)", data=data, return_type="dataframe")
    assert list(out.index) == list(xmat.index)
    assert out.shape[0] == tree.ntips - 1


def test_sigma2_zero_matches_deterministic_mean_exactly(tree, data):
    """Zero residual variance returns the exact Patsy linear predictor."""
    out = tree.pcm.simulate_pgls_trait(
        formula="y ~ x1 + C(group)",
        betas={"Intercept": 0.5, "x1": -1.2, "C(group)[T.B]": 0.7},
        lambda_=1.0,
        sigma2=0.0,
        data=data,
        seed=6,
    )
    xmat = dmatrix("x1 + C(group)", data=data, return_type="dataframe")
    beta_map = {"Intercept": 0.5, "x1": -1.2}
    cat_cols = [col for col in xmat.columns if col not in {"Intercept", "x1"}]
    assert len(cat_cols) == 1
    beta_map[cat_cols[0]] = 0.7
    beta = np.array([beta_map[col] for col in xmat.columns], dtype=float)
    expected = xmat.to_numpy() @ beta
    np.testing.assert_array_equal(out.to_numpy(), expected)


def test_seedsequence_is_reproducible(tree, data):
    """Equivalent SeedSequences reproduce the complete PGLS response."""
    kwargs = {
        "formula": "y ~ x1",
        "betas": {"Intercept": 0.2, "x1": 0.7},
        "data": data,
    }
    first = tree.pcm.simulate_pgls_trait(**kwargs, seed=np.random.SeedSequence(123))
    second = tree.pcm.simulate_pgls_trait(**kwargs, seed=np.random.SeedSequence(123))
    pd.testing.assert_series_equal(first, second)


@pytest.mark.parametrize("sigma2", [-1.0, np.inf, np.nan, True])
def test_sigma2_validation(tree, data, sigma2):
    """Residual variance must be a finite nonnegative real scalar."""
    with pytest.raises(ToytreeError, match="sigma2"):
        tree.pcm.simulate_pgls_trait(
            "y ~ x1",
            {"Intercept": 0.0, "x1": 1.0},
            sigma2=sigma2,
            data=data,
        )


def test_residual_covariance_matches_pagel_lambda(tree):
    """Replicated residuals recover the analytic normalized-tree covariance."""
    lambda_value = 0.6
    sigma2 = 0.7
    work_tree, _ = prepare_lambda_tree(tree, lambda_value)
    base = work_tree.pcm.get_vcv_matrix_from_tree(df=False)
    expected = lambda_value * base
    np.fill_diagonal(expected, np.diag(base))
    expected *= sigma2

    labels = pd.Index(tree.get_tip_labels())
    draws = np.vstack(
        [
            simulate_phylogenetic_residual(
                tree,
                lambda_=lambda_value,
                sigma2=sigma2,
                retained_tips=labels,
                seed=seed,
            ).to_numpy()
            for seed in range(1200)
        ]
    )
    observed = np.cov(draws, rowvar=False, ddof=1)
    relative_error = np.linalg.norm(observed - expected) / np.linalg.norm(expected)
    assert relative_error < 0.18


def test_uniform_tree_rescaling_does_not_change_seeded_response(tree, data):
    """PGLS covariance is defined after normalizing the tree to height one."""
    scaled = tree.mod.edges_scale_to_root_height(10.0)
    kwargs = {
        "formula": "y ~ x1",
        "betas": {"Intercept": 0.3, "x1": -0.8},
        "lambda_": 0.5,
        "sigma2": 0.7,
        "data": data,
        "seed": 999,
    }
    original = tree.pcm.simulate_pgls_trait(**kwargs)
    rescaled = scaled.pcm.simulate_pgls_trait(**kwargs)
    pd.testing.assert_series_equal(original, rescaled)


def test_inplace_matches_series_and_clears_stale_values(tree, data, tips):
    """Store by tip identity and clear excluded tips and ancestral values."""
    tree.set_node_data("y", {n.idx: 99 for n in tree}, inplace=True)
    tree.treenode.name = tips[1]
    data = data.copy()
    data.loc[tips[0], "x1"] = np.nan
    tree.set_node_data("x1", dict(enumerate(data.x1)), inplace=True)
    kwargs = dict(formula="y ~ x1", betas={"Intercept": 0.2, "x1": 0.8}, seed=3)
    expected = tree.pcm.simulate_pgls_trait(**kwargs)
    assert (tree.get_node_data("y") == 99).all()
    lengths = tree.get_node_data("dist").copy()
    out = tree.pcm.simulate_pgls_trait(**kwargs, inplace=True)
    pd.testing.assert_series_equal(out, expected)
    for node in tree:
        wanted = out.get(node.name, np.nan) if node.is_leaf() else np.nan
        assert node.y == wanted or (np.isnan(node.y) and np.isnan(wanted))
    pd.testing.assert_series_equal(tree.get_node_data("dist"), lengths)


@pytest.mark.parametrize(
    "response", ["name", "dist", "height", "_idx", "children", "y + z"]
)
def test_inplace_rejects_unsafe_names_before_mutation(tree, response):
    """A simulated trait must not overwrite tree structure or identifiers."""
    before = tree.write()
    with pytest.raises(ToytreeError, match="feature name"):
        tree.pcm.simulate_pgls_trait(f"{response} ~ 1", {"Intercept": 0}, inplace=True)
    assert tree.write() == before


def test_duplicate_tip_names_without_dataframe_rejected(tree):
    """Tree-backed predictors require unambiguous tip identities too."""
    tree[1].name = tree[0].name
    with pytest.raises(ToytreeError, match="unique"):
        tree.pcm.simulate_pgls_trait("y ~ 1", {"Intercept": 0}, inplace=True)


@pytest.mark.parametrize(
    "betas", [{"Intercept": [1]}, {"Intercept": 1e308, "height": 1e308}]
)
def test_nonscalar_or_overflowing_mean_rejected(tree, betas):
    """Reject malformed coefficients and overflow before storing any data."""
    formula = "y ~ height" if "height" in betas else "y ~ 1"
    if "height" in betas:
        tree.set_node_data("x", {n.idx: 10 for n in tree}, inplace=True)
        formula = "y ~ x"
        betas = {"Intercept": 1e308, "x": 1e308}
    with pytest.raises(ToytreeError, match="finite"):
        tree.pcm.simulate_pgls_trait(formula, betas, inplace=True)
    assert "y" not in tree.features


def test_inplace_requires_boolean(tree):
    """Reject ambiguous truthy flags."""
    with pytest.raises(ToytreeError, match="bool"):
        tree.pcm.simulate_pgls_trait("y ~ 1", {"Intercept": 0}, inplace="yes")
