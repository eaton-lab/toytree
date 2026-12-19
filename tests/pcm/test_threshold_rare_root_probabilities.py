"""Independent tail integrals distinguish representable mass from support zeros."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel
from toytree.pcm.src.threshold._threshold_probabilities import (
    conditional_category_draws,
    log_normal_interval,
)


def quadrature_log_mass(lo, hi):
    """Integrate a rescaled density directly, without a Normal CDF difference."""
    mode = np.clip(0.0, lo, hi)
    value = quad(
        lambda t: np.exp(-0.5 * ((lo + (hi - lo) * t) ** 2 - mode**2)),
        0,
        1,
        epsabs=1e-13,
        epsrel=1e-13,
    )[0]
    return np.log(value) + np.log(hi - lo) - 0.5 * mode**2 - 0.5 * np.log(2 * np.pi)


@pytest.mark.parametrize(
    "lo,hi", [(5, 6), (8, 9), (30, 30.1), (40, 40.1), (5, 5 + 1e-8), (-6, -5)]
)
def test_tail_interval_agrees_with_scaled_density_integral(lo, hi):
    """Resolve tail mass without subtracting rounded-to-one CDFs."""
    actual = log_normal_interval(lo, hi)
    expected = quadrature_log_mass(lo, hi)
    assert float(actual) == pytest.approx(expected, abs=2e-12)
    if expected > np.log(np.finfo(float).tiny):
        assert np.exp(actual) > 0
    else:
        # Finite log probability survives even below floating-point mass range.
        assert np.isfinite(actual)


@pytest.mark.parametrize("model_type", [ThresholdTreeModel, OUThresholdTreeModel])
@pytest.mark.parametrize(
    "root,low,high,prior_mean",
    [
        (np.exp(-5), np.exp(-6), np.e, 0.0),
        (1.05, 1.0, 1.2, -40.0),
    ],
)
def test_fixed_root_rare_and_extreme_truncated_gap(
    model_type, root, low, high, prior_mean
):
    """Keep a small mass and a ratio of underflowing masses accurate."""
    tree = toytree.tree("(a:.3,b:.8);")
    model = model_type(
        tree, pd.Series([1, 2]), 3, root_state=root, priors={"log_gap_mean": prior_mean}
    )
    fit = SimpleNamespace(
        group_liability_draws=np.array([[[low, high, root]]]),
        threshold_draws=np.array([[[0.0, (low + high) / 2]]]),
    )
    actual, fixed = conditional_category_draws(model, fit, model.root)
    a, b, r = np.log([low, high, root]) - prior_mean
    expected = np.exp(quadrature_log_mass(a, r) - quadrature_log_mass(a, b))
    assert actual[0, 0, 2] == pytest.approx(expected, rel=3e-12)
    assert 0 < actual[0, 0, 2] < 1
    assert actual.sum() == pytest.approx(1, abs=2e-13)
    assert fixed.tolist() == [True, False, False]


@pytest.mark.parametrize("model_type", [ThresholdTreeModel, OUThresholdTreeModel])
def test_empty_conditional_support_is_not_analytic_posterior_zero(model_type):
    """Do not mark a draw-specific empty interval as a fixed posterior mass."""
    tree = toytree.tree("(a:.3,b:.8);")
    model = model_type(tree, pd.Series([1, 2]), 3, root_state=0.8)
    fit = SimpleNamespace(
        group_liability_draws=np.array([[[1.0, 1.4, 0.8]]]),
        threshold_draws=np.array([[[0.0, 1.2]]]),
    )
    actual, fixed = conditional_category_draws(model, fit, model.root)
    # The feasible gap is (1, 1.4), wholly above this root. This is an exact
    # conditional zero, not underflow, but other liability draws can change it.
    np.testing.assert_array_equal(actual, [[[0.0, 1.0, 0.0]]])
    assert fixed.tolist() == [True, False, False]
