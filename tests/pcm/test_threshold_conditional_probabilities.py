"""Independent checks of conditional expectations and numerical interval masses."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.stats import norm

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_probabilities import (
    conditional_category_draws,
    log_normal_interval,
)
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import (
    _fit,
    _probability_summary,
)
from toytree.utils import ToytreeError


@pytest.mark.parametrize(
    "a,b",
    [
        (-np.inf, np.inf),
        (-np.inf, -38),
        (38, np.inf),
        (9, 9.01),
        (-2, 3),
        (0, 1e-16),
        (1, np.nextafter(1.0, np.inf)),
        (40, 40.000001),
    ],
)
def test_log_interval_independent_scaled_quadrature(a, b):
    """Integrate a scaled density so the independent reference never underflows."""
    mode = np.clip(0.0, a, b)
    if np.isfinite(a) and np.isfinite(b):
        # Integrate in relative coordinates even when there is no representable
        # floating-point midpoint between the physical interval endpoints.
        width = b - a
        value = quad(
            lambda u: np.exp(-0.5 * ((a + width * u) ** 2 - mode**2)),
            0,
            1,
            epsabs=1e-12,
            epsrel=1e-12,
        )[0]
        expected = np.log(width) + np.log(value) + norm.logpdf(mode)
    else:
        value = quad(
            lambda z: np.exp(-0.5 * (z * z - mode * mode)),
            a,
            b,
            epsabs=1e-12,
            epsrel=1e-12,
        )[0]
        expected = np.log(value) + norm.logpdf(mode)
    assert float(log_normal_interval(a, b)) == pytest.approx(expected, abs=2e-12)
    assert float(log_normal_interval(-b, -a)) == pytest.approx(expected, abs=2e-12)


def test_empty_interval_is_impossible_not_clipped():
    """Impossible intervals remain impossible; invalid endpoints are rejected."""
    assert np.isneginf(log_normal_interval(1, 1))
    with pytest.raises(ToytreeError, match="NaN"):
        log_normal_interval(np.nan, 1)


def test_conditional_probabilities_match_dense_precision_and_paired_cuts():
    """Build a precision matrix directly from edges, independent of model weights."""
    tree = toytree.tree("((a:.2,b:.7):.4,c:1.3);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float), 3)
    rng = np.random.default_rng(512)
    values = rng.normal(size=(2, 30, tree.nnodes))
    cuts = np.stack((np.zeros((2, 30)), np.exp(rng.normal(size=(2, 30)))), axis=-1)
    fit = SimpleNamespace(group_liability_draws=values, threshold_draws=cuts)
    precision = np.zeros((tree.nnodes, tree.nnodes))
    precision[-1, -1] = 1 / 4
    for node in tree[:-1]:
        i, j = node.idx, node.up.idx
        precision[i, i] += 1 / node.dist
        precision[j, j] += 1 / node.dist
        precision[i, j] -= 1 / node.dist
        precision[j, i] -= 1 / node.dist
    for group in range(tree.nnodes):
        row = precision[group].copy()
        diagonal, row[group] = row[group], 0
        mean = -(values @ row) / diagonal
        expected = np.diff(
            norm.cdf(
                np.concatenate(
                    (np.full((2, 30, 1), -np.inf), cuts, np.full((2, 30, 1), np.inf)),
                    axis=-1,
                ),
                loc=mean[..., None],
                scale=1 / np.sqrt(diagonal),
            ),
            axis=-1,
        )
        actual, fixed = conditional_category_draws(model, fit, group)
        np.testing.assert_allclose(actual, expected, atol=4e-16)
        np.testing.assert_allclose(actual.sum(axis=-1), 1, atol=4e-16)
        assert not fixed.any()


def test_zero_edges_observed_groups_and_fixed_root_with_free_cuts():
    """Observed contractions and fixed-root categories preserve exact semantics."""
    tree = toytree.tree("((a:0,b:.7):.4,c:1);")
    model = ThresholdTreeModel(tree, pd.Series([1], index=["a"]), 3, root_state=0.8)
    fit = _fit(model, 2, 80, 20, 1, 842)
    p, errors, records = _probability_summary(model, fit)
    group = model.node_groups[0]
    np.testing.assert_array_equal(p[group], [0, 1, 0])
    np.testing.assert_array_equal(errors[group], 0)
    assert records[(model.root, 0)]["fixed"]
    conditional, _ = conditional_category_draws(model, fit, model.root)
    np.testing.assert_allclose(p[model.root], conditional.mean(axis=(0, 1)))
    # Cutpoint averaging replaces indicator counting without changing draws.
    assert np.any((conditional[..., 1:] > 0) & (conditional[..., 1:] < 1))


def test_analytically_constant_conditional_probability_has_zero_mcse():
    """An exactly known expectation can describe an uncertain ancestral category."""
    tree = toytree.tree("(a:1,b:2);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float), 2, root_state=0.4)
    fit = _fit(model, 2, 60, 10, 1, 42)
    p, errors, records = _probability_summary(model, fit)
    assert p[0, 0] == pytest.approx(norm.cdf(-0.4))
    np.testing.assert_array_equal(errors, 0)
    assert all(row["fixed"] for row in records.values())
    assert 0 < p[0, 0] < 1  # Fixed estimator is not a certain category.


@pytest.mark.parametrize("method", ["bad", None, True, []])
def test_invalid_probability_method_rejected_before_fit(method, tmp_path):
    """Invalid estimator choices fail without creating persistent storage."""
    tree = toytree.tree("(a:1,b:1);")
    with pytest.raises(ToytreeError, match="probability_method"):
        tree.pcm.fit_discrete_threshold_mcmc(
            pd.Series([0, 1]),
            2,
            probability_method=method,
            storage_path=tmp_path / "unused",
        )
    assert not (tmp_path / "unused").exists()
