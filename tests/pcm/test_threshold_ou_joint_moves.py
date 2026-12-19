"""Independent density/geometry gates for OU mean/liability interweaving."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm, truncnorm

import toytree
from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel
from toytree.pcm.src.threshold._threshold_ou_moves import (
    _joint_shift,
    mean_direction,
    shift_conditional,
)
from toytree.pcm.src.threshold._threshold_ou_sampler import (
    TruncatedNormal,
    _initial_state,
    prepare_sampler,
)


def make_case(root_model, alpha=0.7, zero=False, partial=False):
    """Include non-ultrametric branches, mixed regimes and an internal observation."""
    tree = toytree.tree(
        "((a:.3,b:.6)i:0,c:.9)r;" if zero else "((a:.3,b:.6)i:.4,c:.9)r;"
    )
    options = (
        dict(root_state=0.2) if root_model == "fixed" else dict(root_model=root_model)
    )
    model = OUThresholdTreeModel(
        tree,
        pd.Series({"a": 0, "b": 1, "c": 2, "i": 1}),
        3,
        thresholds=[0, 1.3],
        alpha=alpha,
        regime=pd.Series([0, 1, 1, 0, 0]),
        optimum={0: None, 1: -0.4 if partial else None},
        priors=dict(optimum_mean={0: 0.2, 1: -0.3}, optimum_sd={0: 0.7, 1: 1.2}),
        **options,
    )
    sampler = TruncatedNormal(np.random.default_rng(431))
    prepare_sampler(sampler)
    values, logs, cuts = _initial_state(model, sampler)
    return model, sampler, values, logs, cuts


@pytest.mark.parametrize("root_model", ["prior", "optimum", "fixed"])
@pytest.mark.parametrize("alpha", [1e-12, 0.7, 1e4])
@pytest.mark.parametrize("zero,partial", [(False, False), (True, True)])
def test_direction_matches_independent_dense_linear_system(
    root_model, alpha, zero, partial
):
    """Solve edge equations as a dense system, independently of tree propagation."""
    model, _, values, logs, cuts = make_case(root_model, alpha, zero, partial)
    selected = model.optimum_free
    move_root = root_model == "prior"
    weights = mean_direction(model, selected, move_root)
    system = np.eye(model.ngroups)
    system[model.edge_child, model.edge_parent] = -np.exp(-alpha * model.edge_time)
    rhs = np.zeros(model.ngroups)
    rhs[model.edge_child] = (
        -np.expm1(-alpha * model.edge_time) * selected[model.edge_regime]
    )
    rhs[model.root] = selected[model.root_regime] if model.root_tied else move_root
    np.testing.assert_allclose(weights, np.linalg.solve(system, rhs), atol=2e-15)
    mean, sd, lo, hi = shift_conditional(
        model, values, cuts, selected, move_root, weights
    )
    assert lo <= 0 < hi
    # Check the entire unnormalized joint density ratio, including mixed-regime
    # edges out of tied roots and independent Normal priors. Alpha and cuts stay fixed.
    delta = min(0.1, hi / 2) if hi > 0 else max(-0.1, lo / 2)
    old = model.joint_log_density(values, logs)
    proposed = values + weights * delta
    model.set_process(model.alpha, model.optima + selected * delta)
    if model.root_tied:
        proposed[model.root] = model.optima[model.root_regime]
    observed = model.joint_log_density(proposed, logs) - old
    expected = norm.logpdf(delta, mean, sd) - norm.logpdf(0, mean, sd)
    assert observed == pytest.approx(expected, abs=2e-8)


@pytest.mark.parametrize("root_model", ["prior", "optimum", "fixed"])
def test_shift_draws_match_independent_truncated_normal(root_model):
    """Freeze the innovations and compare the full conditional first two moments."""
    model, sampler, values, _, cuts = make_case(root_model)
    selected = model.optimum_free
    move_root = root_model == "prior"
    weights = mean_direction(model, selected, move_root)
    mean, sd, lo, hi = shift_conditional(
        model, values, cuts, selected, move_root, weights
    )
    target = truncnorm((lo - mean) / sd, (hi - mean) / sd, loc=mean, scale=sd)
    original = model.optima.copy()
    draws = []
    for _ in range(2500):
        model.set_process(model.alpha, original)
        proposed = values.copy()
        _joint_shift(model, proposed, cuts, sampler, selected, move_root)
        delta = model.optima[0] - original[0]
        draws.append(delta)
        before = (
            values[model.edge_child]
            - model.a * values[model.edge_parent]
            - model.d * original[model.edge_regime]
        )
        after = (
            proposed[model.edge_child] - model.a * proposed[model.edge_parent] - model.b
        )
        np.testing.assert_allclose(after, before, atol=2e-14)
        if model.root_tied:
            assert proposed[model.root] == model.optima[model.root_regime]
        if root_model == "fixed":
            assert proposed[model.root] == values[model.root]
    draws = np.asarray(draws)
    assert abs(draws.mean() - target.mean()) < 6 * target.std() / np.sqrt(len(draws))
    variance_of_square = target.moment(4) - target.moment(2) ** 2
    assert abs(np.mean(draws**2) - target.moment(2)) < 6 * np.sqrt(
        variance_of_square / len(draws)
    )


def test_affine_change_of_coordinates_has_unit_jacobian():
    """Changing to innovations and mean differences needs no density correction."""
    model, _, values, _, _ = make_case("optimum")
    selected = model.optimum_free
    weights = mean_direction(model, selected, False)
    groups = np.arange(model.ngroups) != model.root
    # Coordinates are free liabilities, theta0, and theta1. Invariant variables
    # are liabilities-w*theta0 and theta1-theta0; theta0 is the sampled coordinate.
    dimension = groups.sum() + 2
    transform = np.eye(dimension)
    transform[:-2, -2] = -weights[groups]
    transform[-1, -2] = -1
    assert np.linalg.det(transform) == pytest.approx(1.0)


def test_prior_root_direction_preserves_fixed_optima():
    """An estimated root can move with descendants when all optima are fixed."""
    tree = toytree.tree("(a:.2,b:1)r;")
    model = OUThresholdTreeModel(
        tree, pd.Series({"a": 0, "b": 1}), 2, alpha=1, optimum=-0.3, root_model="prior"
    )
    sampler = TruncatedNormal(np.random.default_rng(9))
    prepare_sampler(sampler)
    values, _, cuts = _initial_state(model, sampler)
    optimum = model.optima.copy()
    previous = values.copy()
    _joint_shift(model, values, cuts, sampler, model.optimum_free, True)
    np.testing.assert_array_equal(model.optima, optimum)
    delta = values[model.root] - previous[model.root]
    assert delta != 0
    np.testing.assert_allclose(
        values - previous, np.r_[np.exp(-np.array([0.2, 1])), 1] * delta
    )


def test_boundary_roundoff_keeps_one_joint_direction(monkeypatch):
    """An upper-bound rounding correction changes the shift, never one node alone."""
    tree = toytree.tree("(a:.2,b:.5)r;")
    model = OUThresholdTreeModel(
        tree,
        pd.Series({"a": 0, "b": 1}),
        2,
        alpha=1.0,
    )
    model.set_process(1.0, [0.2])
    values = np.array([-0.5, 0.5, 0.2])
    previous = values.copy()
    sampler = TruncatedNormal(np.random.default_rng(9))
    prepare_sampler(sampler)
    monkeypatch.setattr(sampler, "sample", lambda mean, sd, lo, hi: hi)
    _joint_shift(model, values, np.array([0.0]), sampler, model.optimum_free, False)
    assert values[0] < 0
    assert values[-1] == model.optima[0]
    assert sampler.joint_roundoff_corrections > 0
    np.testing.assert_allclose(values - previous, np.full(3, 0.5), atol=2e-16)


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_all_zero_edges_retain_one_exact_root_optimum(sampler):
    """A contracted tree still supports a truncated prior optimum update."""
    tree = toytree.tree("((a:0,b:0):0,c:0)r;")
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        pd.Series({"a": 0, "b": 0, "c": 0}),
        2,
        model="OU",
        sampler=sampler,
        alpha=1.0,
        nchains=2,
        nsteps=100,
        burnin=40,
        seed=291,
    )
    assert fit.complete
    assert fit.group_liability_draws.shape == (2, 60, 1)
    assert np.all(fit.root_draws < 0)
    np.testing.assert_array_equal(fit.root_draws, fit.optimum_draws[:, :, 0])
    if sampler == "blocked":
        assert fit.chain_diagnostics.optimum_joint_updates.eq(100).all()


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_all_zero_edges_with_independent_root_prior(sampler):
    """The collapsed tree has a known truncated Normal root posterior."""
    tree = toytree.tree("(a:0,b:0)r;")
    model = OUThresholdTreeModel(
        tree,
        pd.Series({"a": 1, "b": 1}),
        2,
        alpha=1.0,
        optimum=0.0,
        root_model="prior",
        priors={"root_mean": 0.2, "root_sd": 0.7},
    )
    mean = model.conditional_means(np.array([0.5]))
    np.testing.assert_allclose(mean, [0.2], atol=1e-15)
    np.testing.assert_allclose(model.conditional_sd, [0.7], atol=1e-15)
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        pd.Series({"a": 1, "b": 1}),
        2,
        model="OU",
        sampler=sampler,
        alpha=1.0,
        optimum=0.0,
        root_model="prior",
        priors={"root_mean": 0.2, "root_sd": 0.7},
        nchains=2,
        nsteps=1500,
        burnin=200,
        seed=292,
    )
    assert fit.complete
    target = truncnorm(-0.2 / 0.7, np.inf, loc=0.2, scale=0.7)
    assert abs(fit.root_draws.mean() - target.mean()) < 6 * target.std() / np.sqrt(2600)
