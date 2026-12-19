"""Root estimators checked against independent full densities and quadrature."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.stats import norm

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel
from toytree.pcm.src.threshold._threshold_probabilities import conditional_category_draws


@pytest.mark.parametrize("zero_edges", [False, True])
@pytest.mark.parametrize("regimes", [False, True])
@pytest.mark.parametrize("alpha", [1e-7, 1.2, 200.0])
def test_tied_root_integrates_full_optimum_density(regimes, alpha, zero_edges):
    """Edges away from the root also inform the root-regime optimum."""
    tree = toytree.tree(
        "(z:0,((a:.2,b:.7):.4,c:1.3):0);" if zero_edges else "((a:.2,b:.7):.4,c:1.3);"
    )
    regime = pd.Series([int(n.name in ("b", "c")) for n in tree]) if regimes else None
    model = OUThresholdTreeModel(
        tree, pd.Series({"a": 1, "b": 1, "c": 2}), 4, regime=regime
    )
    rng = np.random.default_rng(762)
    values = rng.normal(size=(2, 7, model.ngroups))
    cuts = np.concatenate(
        (np.zeros((2, 7, 1)), np.cumsum(np.exp(rng.normal(size=(2, 7, 2))), axis=-1)),
        axis=-1,
    )
    for name in ("a", "b"):
        group = model.node_groups[tree.get_nodes(name)[0].idx]
        values[..., group] = cuts[..., 1] * 0.3
    values[..., model.node_groups[tree.get_nodes("c")[0].idx]] = cuts[..., 1:].mean(
        axis=-1
    )
    process = rng.normal(size=(2, 7, 1 + len(model.regime_labels)))
    process[..., 0] = alpha
    fit = SimpleNamespace(
        group_liability_draws=values, threshold_draws=cuts, process_draws=process
    )
    actual, fixed = conditional_category_draws(model, fit, model.root)
    for idx in np.ndindex(2, 7):

        def density(theta):
            x = values[idx][model.node_groups].copy()
            x[model.node_groups == model.root] = theta
            optima = process[idx][1:].copy()
            optima[model.root_regime] = theta
            result = norm.logpdf(theta, 0, 2)
            for node in tree[:-1]:
                if node.dist == 0:
                    continue
                a = np.exp(-alpha * node.dist)
                v = -np.expm1(-2 * alpha * node.dist) / (2 * alpha)
                mu = (
                    a * x[node.up.idx]
                    + (-np.expm1(-alpha * node.dist))
                    * optima[int(model.regime_codes[node.idx])]
                )
                result += norm.logpdf(x[node.idx], mu, np.sqrt(v))
            return result

        f0, fm, fp = density(0), density(-1), density(1)
        precision = 2 * f0 - fm - fp
        mean = (fp - fm) / (2 * precision)
        bounds = np.r_[-np.inf, cuts[idx], np.inf]
        expected = np.diff(norm.cdf(bounds, mean, 1 / np.sqrt(precision)))
        np.testing.assert_allclose(actual[idx], expected, atol=3e-13)
    assert not fixed.any()
    # A conditional expectation must not depend on the variable integrated out.
    process[..., 1 + model.root_regime] += 100
    values[..., model.root] -= 50
    np.testing.assert_array_equal(
        actual, conditional_category_draws(model, fit, model.root)[0]
    )


@pytest.mark.parametrize("model_type", [ThresholdTreeModel, OUThresholdTreeModel])
@pytest.mark.parametrize("nstates", [3, 4])
def test_fixed_root_gap_integral_against_piecewise_quadrature(model_type, nstates):
    """Integrate the prior on intervals delimited by all category changes."""
    tree = toytree.tree("(a:.3,b:.8,c:1.2);")
    model = model_type(tree, pd.Series([0, 1, 2]), nstates, root_state=0.8)
    cuts = np.array([[[0, 0.7, 1.4][: nstates - 1], [0, 1.1, 1.5][: nstates - 1]]])
    values = np.array([[[-0.2, 0.3, 1.2, 0.8], [-0.8, 0.5, 1.3, 0.8]]])
    fit = SimpleNamespace(group_liability_draws=values, threshold_draws=cuts)
    actual, fixed = conditional_category_draws(model, fit, model.root)
    for idx in np.ndindex(1, 2):
        base = cuts[idx].copy()
        base[1:] -= base[1]
        points = [0.0]
        for x in values[idx]:
            points.extend(x - base[1:])
        endpoints = np.r_[
            -np.inf, np.log(sorted(set(p for p in points if p > 0))), np.inf
        ]
        mass = np.zeros(nstates)
        for lo, hi in zip(endpoints[:-1], endpoints[1:]):
            midpoint = (
                hi - 1
                if np.isneginf(lo)
                else lo + 1
                if np.isposinf(hi)
                else (lo + hi) / 2
            )
            candidate = base.copy()
            candidate[1:] += np.exp(midpoint)
            categories = (values[idx][:, None] >= candidate).sum(axis=-1)
            if np.all(categories[:3] == [0, 1, 2]):
                mass[categories[-1]] += quad(norm.pdf, lo, hi, epsabs=1e-13)[0]
        np.testing.assert_allclose(actual[idx], mass / mass.sum(), atol=1e-13)
    assert fixed.tolist() == [True] + [False] * (nstates - 1)
    assert np.any((actual > 0) & (actual < 1))


@pytest.mark.parametrize("model_type", [ThresholdTreeModel, OUThresholdTreeModel])
def test_observed_root_through_zero_edge_is_exact(model_type):
    """Keep observed contracted-root categories exact under both models."""
    tree = toytree.tree("(a:0,b:1);")
    model = model_type(tree, pd.Series([1], index=["a"]), 3)
    fit = SimpleNamespace(threshold_draws=np.array([[[0.0, 1.0]]]))
    p, fixed = conditional_category_draws(model, fit, model.root)
    np.testing.assert_array_equal(p, [[[0, 1, 0]]])
    assert fixed.all()


@pytest.mark.parametrize(
    "settings",
    [dict(model="OU"), dict(model="OU", root_state=0.8), dict(root_state=0.8)],
)
def test_probability_estimators_preserve_samples(settings):
    """Changing the estimator preserves complete fixed-budget chain streams."""
    tree = toytree.tree("(a:.3,b:.6,c:1);")
    data = pd.Series([0, 1, 2])
    fits = [
        tree.pcm.fit_discrete_threshold_mcmc(
            data,
            3,
            **settings,
            nchains=2,
            nsteps=160,
            burnin=40,
            sampler="blocked",
            seed=81,
            probability_method=method,
        )
        for method in ("conditional", "indicator")
    ]
    for name in ("group_liability_draws", "threshold_draws", "process_draws"):
        if getattr(fits[0], name) is not None:
            np.testing.assert_array_equal(
                getattr(fits[0], name), getattr(fits[1], name)
            )


@pytest.mark.parametrize("model_type", [ThresholdTreeModel, OUThresholdTreeModel])
def test_first_positive_category_is_analytic_when_cuts_have_no_observations(model_type):
    """Negative observations leave every positive gap at its independent prior."""
    tree = toytree.tree("(a:.3,b:.8);")
    model = model_type(tree, pd.Series([0, 0]), 4, root_state=0.8)
    fit = SimpleNamespace(
        group_liability_draws=np.array([[[-0.2, -0.5, 0.8], [-0.7, -0.4, 0.8]]]),
        threshold_draws=np.array([[[0.0, 0.7, 1.4], [0.0, 1.1, 1.5]]]),
    )
    probabilities, fixed = conditional_category_draws(model, fit, model.root)
    np.testing.assert_allclose(probabilities[..., 1], norm.sf(np.log(0.8)), atol=2e-16)
    assert fixed.tolist() == [True, True, False, False]
