"""Posterior prediction preserves draw pairing and uses fresh innovations."""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import norm

import toytree
from validation.pcm_inference.threshold_predictive import (
    discordance,
    nearest_tip_pairs,
    posterior_predictive,
)


@pytest.mark.parametrize("model", ["BM", "OU", "regime"])
def test_predictive_mixture_against_independent_gaussian_laws(model):
    """Check moments and categories within each paired posterior component."""
    tree = toytree.tree("(a:.3,b:.8);")
    root = np.array([[-0.4, 0.6]])
    cuts = np.array([[[0.0, 0.5], [0.0, 1.2]]])
    alpha = np.array([[0.4, 1.6]])
    optima = np.array([[[-0.2, 0.8], [0.5, -0.3]]])
    process = (
        None if model == "BM" else np.concatenate((alpha[..., None], optima), axis=-1)
    )
    fit = SimpleNamespace(
        complete=True,
        root_draws=root,
        threshold_draws=cuts,
        state_labels=("low", "mid", "high"),
        process_draws=process,
        alpha_draws=alpha,
        optimum_draws=optima,
        regime_supplied=model == "regime",
        regime_labels=("wet", "dry"),
        regime_codes=np.array([0, 1, 0]),
    )
    result = posterior_predictive(tree, fit, nsims=3500, seed=749)
    time = np.array([0.3, 0.8])
    for d in range(2):
        chosen = result["indices"][:, 1] == d
        if model == "BM":
            means, variance = np.full(2, root[0, d]), time
        else:
            a = np.exp(-alpha[0, d] * time)
            theta = optima[0, d] if model == "regime" else optima[0, d, 0]
            means = a * root[0, d] + (1 - a) * theta
            variance = -np.expm1(-2 * alpha[0, d] * time) / (2 * alpha[0, d])
        latent = result["liabilities"][chosen]
        np.testing.assert_array_less(
            np.abs(latent.mean(axis=0) - means), 6 * np.sqrt(variance / chosen.sum())
        )
        np.testing.assert_array_less(
            np.abs(latent.var(axis=0) - variance),
            6 * variance * np.sqrt(2 / (chosen.sum() - 1)),
        )
        actual = (
            result["states"][chosen, :, None] == np.asarray(fit.state_labels)
        ).mean(axis=0)
        expected = np.diff(
            norm.cdf(
                np.r_[
                    -np.inf,
                    cuts[0, d],
                    np.inf,
                ][:, None],
                means,
                np.sqrt(variance),
            ),
            axis=0,
        ).T
        np.testing.assert_array_less(
            np.abs(actual - expected),
            6 * np.sqrt(expected * (1 - expected) / chosen.sum()) + 0.002,
        )
    # Conditional independence of new terminal innovations on this star tree.
    assert abs(np.corrcoef(latent.T)[0, 1]) < 0.12


def test_clustering_checks_observed_subset_and_unique_pairs():
    """Distinguish clustering with identical counts and honor missing tips."""
    tree = toytree.tree("((a:1,b:1):5,(c:1,d:1):5);")
    pairs = nearest_tip_pairs(tree)
    np.testing.assert_array_equal(pairs, [[0, 1], [2, 3]])
    np.testing.assert_array_equal(
        discordance([[0, 0, 1, 1], [0, 1, 0, 1]], pairs), [0, 1]
    )
    pairs = nearest_tip_pairs(tree, [True, False, True, True])
    assert 1 not in pairs
    with pytest.raises(ValueError):
        nearest_tip_pairs(tree, [True, False, False, False])
