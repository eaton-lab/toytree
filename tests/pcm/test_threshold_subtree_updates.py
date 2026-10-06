"""Subtree schedules retain exact targets, support, and checkpoint reproducibility."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

import toytree
from tests.pcm.test_threshold_execution import assert_identical
from toytree.pcm.src.traits._threshold_diagnostics import chain_diagnostics
from toytree.pcm.src.traits._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold.fit import _fit

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


@pytest.mark.parametrize("schedule", ["uniform4", "size_balanced"])
def test_subtree_schedule_parallel_and_resume_match(schedule, tmp_path):
    """Fixed geometry schedules need no hidden adaptive state to replay."""
    tree = toytree.tree("(((a:0,b:.3):.2,c:.7):.4,d:1.2);")
    model = ThresholdTreeModel(tree, pd.Series([0, 1, 2, None]), 3)
    model._subtree_schedule = schedule
    controls = dict(nchains=2, nsteps=140, burnin=20, thin=3)
    expected = _fit(model, seed=25, **controls)
    _fit(model, seed=25, **dict(controls, nsteps=83), storage_path=tmp_path)
    actual = _fit(
        model, seed=None, **controls, storage_path=tmp_path, resume=True, njobs=2
    )
    assert_identical(actual, expected)
    assert actual.execution_provenance["experimental_subtree_schedule"] == schedule
    model._subtree_schedule = "single"
    with pytest.raises(ToytreeError, match="Cannot resume"):
        _fit(model, seed=None, **controls, storage_path=tmp_path, resume=True)


@pytest.mark.parametrize("schedule", [[], True, "adaptive"])
def test_subtree_invalid_schedule_rejected(schedule):
    """Experimental schedules are explicit, never silently defaulted."""
    model = ThresholdTreeModel(toytree.tree("(a:1,b:1);"), pd.Series([0, 1]), 2)
    model._subtree_schedule = schedule
    with pytest.raises(ToytreeError, match="subtree schedule"):
        _fit(model, 2, 100, 20, 1, 34)


@pytest.mark.parametrize("schedule", ["single", "uniform4", "size_balanced"])
def test_star_without_subtrees_keeps_original_stream(schedule):
    """No nonroot internal groups means no extra random draws or empty-pool errors."""
    model = ThresholdTreeModel(toytree.tree("(a:1,b:1,c:.4);"), pd.Series([0, 2, 1]), 3)
    expected = _fit(model, 2, 100, 20, 1, 21)
    model._subtree_schedule = schedule
    assert_identical(_fit(model, 2, 100, 20, 1, 21), expected)


def test_subtree_translation_conditional_matches_independent_edge_density():
    """Every internal edge difference is unchanged; only the incoming edge matters."""
    tree = toytree.tree("(((a:.1,b:.3):.2,c:.7):.4,d:1.2);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float), 3)
    values = np.linspace(-1, 1, tree.nnodes)
    for group in model.subtree_roots:
        indices = model.subtree(group)
        for delta in [-0.8, 0.2, 1.4]:
            translated = values.copy()
            translated[indices] += delta

            def independent_density(x):
                return sum(
                    norm.logpdf(x[n.idx], x[n.up.idx], np.sqrt(n.dist))
                    for n in tree[:-1]
                ) + norm.logpdf(x[-1], scale=2)

            difference = independent_density(translated) - independent_density(values)
            mean = values[model.parent[group]] - values[group]
            sd = np.sqrt(model.incoming_time[group])
            assert difference == pytest.approx(
                norm.logpdf(delta, mean, sd) - norm.logpdf(0, mean, sd), abs=3e-13
            )


@pytest.mark.parametrize("schedule", ["uniform4", "size_balanced", "collapsed"])
@pytest.mark.parametrize("root", [None, 0.2])
def test_nonstar_posterior_matches_selected_gaussian_moments(schedule, root):
    """A single observed high tip has analytic multivariate truncated-Normal moments.

    This non-star target exercises actual subtree translations, an exact zero
    edge, missing tips, fixed/free roots, and known nonzero category boundaries.
    Covariance is constructed directly from edge membership, without production
    covariance, simulation, model-density, or conditional-update helpers.
    """
    tree = toytree.tree("(((a:.4,b:.7):.3,c:0):.5,d:1.4);")
    paths = []
    for node in tree:
        path = set()
        while node.up is not None:
            path.add(node.idx)
            node = node.up
        paths.append(path)
    prior_variance = 4.0 if root is None else 0.0
    covariance = np.array(
        [
            [prior_variance + sum(tree[j].dist for j in a & b) for b in paths]
            for a in paths
        ]
    )
    mean = np.zeros(tree.nnodes) + (0.0 if root is None else root)
    y = tree.get_nodes("a")[0].idx
    sd = np.sqrt(covariance[y, y])
    alpha = (0.8 - mean[y]) / sd
    mills = norm.pdf(alpha) / norm.sf(alpha)
    shift = covariance[:, y] / sd * mills
    target_mean = mean + shift
    target_second = (
        covariance
        + np.outer(mean, mean)
        + np.outer(mean, shift)
        + np.outer(shift, mean)
        + np.outer(covariance[:, y], covariance[:, y])
        / covariance[y, y]
        * alpha
        * mills
    )
    model = ThresholdTreeModel(
        tree, pd.Series([2], index=["a"]), 3, thresholds=[0, 0.8], root_state=root
    )
    if schedule == "collapsed":
        model._collapsed_terminal = True
    else:
        model._subtree_schedule = schedule
    fit = _fit(model, 4, 7000, 1000, 1, 1287)
    assert fit.complete
    draws = fit.liability_draws
    for node in range(tree.nnodes):
        if node == tree.nnodes - 1 and root is not None:
            np.testing.assert_array_equal(draws[:, :, node], root)
            continue
        for values, expected in [
            (draws[:, :, node], target_mean[node]),
            (draws[:, :, node] ** 2, target_second[node, node]),
        ]:
            diag = chain_diagnostics(values)
            assert diag["rhat"] < 1.04
            assert diag["ess_mean"] > 200
            assert abs(values.mean() - expected) < 6 * diag["mcse_mean"] + 1e-10
    for i, j in [(0, 1), (1, 3), (4, 5)]:
        product = draws[:, :, i] * draws[:, :, j]
        diag = chain_diagnostics(product)
        assert abs(product.mean() - target_second[i, j]) < 6 * diag["mcse_mean"] + 1e-10


@pytest.mark.parametrize("schedule", ["uniform4", "size_balanced", "collapsed"])
@pytest.mark.parametrize("root", [None, 0.2])
def test_nonstar_free_gaps_match_marginalized_clade_quadrature(schedule, root):
    """A clade root has an analytic Gaussian marginal before observing its tips.

    Marginalizing the outside missing tip and the tree root reduces this tree
    to the independent star quadrature with a different root prior. Thus the
    reference checks subtree translations jointly with *estimated* gaps, and
    Gaussian conditioning supplies the original tree root's posterior moments.
    """
    from validation.pcm_inference.threshold_multigap_reference import (
        star_multigap_moments,
    )

    edge_time = 0.6
    clade_variance = edge_time + (1.0 if root is None else 0.0)
    args = dict(
        durations=[0.4, 0.8, 1.1, 0.7],
        states=[0, 1, 2, 3],
        nstates=4,
        root_mean=0.0 if root is None else root,
        root_sd=np.sqrt(clade_variance),
    )
    reference = star_multigap_moments(**args, order=96)
    higher = star_multigap_moments(**args, order=128)
    np.testing.assert_allclose(
        list(reference["means"].values()),
        list(higher["means"].values()),
        atol=2e-8,
        rtol=0,
    )
    np.testing.assert_allclose(
        list(reference["variances"].values()),
        list(higher["variances"].values()),
        atol=2e-8,
        rtol=0,
    )
    tree = toytree.tree("((a:.4,b:.8,c:1.1,e:.7)clade:.6,d:1.7);")
    model = ThresholdTreeModel(
        tree,
        pd.Series([0, 1, 2, 3], index=["a", "b", "c", "e"]),
        4,
        root_state=root,
        priors=dict(root_sd=1.0, log_gap_mean=-0.5, log_gap_sd=0.5),
    )
    if schedule == "collapsed":
        model._collapsed_terminal = True
    else:
        model._subtree_schedule = schedule
    fit = _fit(model, 4, 8000, 1500, 1, 3813)
    assert fit.complete
    clade = tree.get_nodes("clade")[0].idx
    quantities = {"root_liability": fit.get_liability_draws([clade])[:, :, 0]}
    for index in range(2):
        quantities[f"log_gap[{index}]"] = np.log(
            fit.threshold_draws[:, :, index + 1] - fit.threshold_draws[:, :, index]
        )
        quantities[f"threshold[{index + 1}]"] = fit.threshold_draws[:, :, index + 1]
    means, variances = dict(higher["means"]), dict(higher["variances"])
    if root is None:
        quantities["tree_root"] = fit.root_draws
        means["tree_root"] = means["root_liability"] / clade_variance
        variances["tree_root"] = (
            edge_time / clade_variance + variances["root_liability"] / clade_variance**2
        )
    for name, draws in quantities.items():
        for values, target in [
            (draws, means[name]),
            (draws**2, variances[name] + means[name] ** 2),
        ]:
            diagnostic = chain_diagnostics(values)
            assert diagnostic["rhat"] < 1.04
            assert diagnostic["ess_mean"] > 200
            assert abs(values.mean() - target) < 6 * diagnostic["mcse_mean"] + 2e-8
