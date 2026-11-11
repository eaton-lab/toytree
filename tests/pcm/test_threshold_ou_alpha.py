"""Independent density, Jacobian and execution checks for OU attraction moves."""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import norm

from tests.pcm.test_threshold_ou_joint_moves import make_case
from toytree.pcm.src.threshold._threshold_ou_alpha import (
    transport_innovations,
    update_joint_alpha,
)


@pytest.mark.parametrize("root_model", ["prior", "optimum", "fixed"])
@pytest.mark.parametrize("alpha", [1e-8, 0.7, 1000.0])
@pytest.mark.parametrize("zero", [False, True])
def test_transport_full_density_and_reverse(root_model, alpha, zero):
    """Compare full Gaussian densities including the nonunit Jacobian."""
    model, _, values, logs, _ = make_case(root_model, alpha, zero, partial=True)
    model.alpha_input = None
    model.priors.update(log_alpha_mean=-0.2, log_alpha_sd=0.9)
    # The identity holds independently of discrete support. A separate test
    # exercises rejection when a move leaves an observed category.
    model.observed[:] = -1
    before = model.joint_log_density(values, logs)
    original_v = model.v.copy()
    old_z = (
        values[model.edge_child] - model.a * values[model.edge_parent] - model.b
    ) / np.sqrt(model.v)
    new_alpha = alpha * 1.3
    proposed, log_jacobian = transport_innovations(model, values, new_alpha)
    assert model.alpha == alpha  # The proposal is side-effect free.
    model.set_process(new_alpha, model.optima)
    new_z = (
        proposed[model.edge_child] - model.a * proposed[model.edge_parent] - model.b
    ) / np.sqrt(model.v)
    np.testing.assert_allclose(new_z, old_z, atol=2e-13, rtol=2e-13)
    # Independent direct OU variance formula (these times avoid cancellation).
    variance = -np.expm1(-2 * new_alpha * model.edge_time) / (2 * new_alpha)
    expected_jacobian = np.log(np.sqrt(variance / original_v)).sum()
    assert log_jacobian == pytest.approx(expected_jacobian, abs=1e-12)
    expected = norm.logpdf(np.log(new_alpha), -0.2, 0.9) - norm.logpdf(
        np.log(alpha), -0.2, 0.9
    )
    actual = model.joint_log_density(proposed, logs) - before + log_jacobian
    assert actual == pytest.approx(expected, abs=2e-10)
    restored, reverse_jacobian = transport_innovations(model, proposed, alpha)
    np.testing.assert_allclose(restored, values, atol=2e-13, rtol=2e-13)
    assert reverse_jacobian == pytest.approx(-log_jacobian, abs=1e-12)
    assert proposed[model.root] == values[model.root]


@pytest.mark.parametrize("root_model", ["prior", "optimum", "fixed"])
def test_transport_jacobian_against_finite_differences(root_model):
    """Numerically differentiate every free liability coordinate independently."""
    model, _, values, _, _ = make_case(root_model)
    active = np.arange(model.ngroups)
    if root_model != "prior":
        active = active[active != model.root]
    columns = []
    for index in active:
        offset = np.zeros_like(values)
        offset[index] = 1e-5
        plus, expected = transport_innovations(model, values + offset, 1.2)
        minus, _ = transport_innovations(model, values - offset, 1.2)
        columns.append((plus[active] - minus[active]) / 2e-5)
    sign, determinant = np.linalg.slogdet(np.column_stack(columns))
    assert sign == 1
    assert determinant == pytest.approx(expected, abs=2e-10)


@pytest.mark.parametrize("invalid", [True, False])
def test_rejected_proposal_leaves_process_and_liabilities_intact(invalid):
    """Distinguish nonrepresentable attraction from ordinary category rejection."""
    model, sampler, values, _, cuts = make_case("fixed")
    model.alpha_input = None
    model.priors.update(log_alpha_mean=0.0, log_alpha_sd=1.0)
    if not invalid:
        # Pin a terminal just below its category boundary; a drastic variance
        # contraction pulls it towards the positive optimum and outside state 0.
        model.set_process(model.alpha, [0.5, 0.5])
        values[model.edge_child[0]] = -1e-12
    previous = values.copy()
    original_alpha, original_optima = model.alpha, model.optima.copy()
    sampler.rng = SimpleNamespace(
        normal=lambda **kw: 1000 if invalid else 20, uniform=lambda: 0.5
    )
    update_joint_alpha(model, values, cuts, sampler, step=10, burnin=10)
    np.testing.assert_array_equal(values, previous)
    np.testing.assert_array_equal(model.optima, original_optima)
    assert model.alpha == original_alpha
    assert sampler.alpha_joint_proposals == 1
    assert sampler.alpha_joint_accepts == 0
    assert sampler.alpha_joint_invalid_proposals == int(invalid)
    assert sampler.alpha_joint_support_rejections == int(not invalid)
    assert sampler.alpha_joint_tuning_steps == 0


def test_fixed_alpha_consumes_no_randomness_or_tuning():
    """An unused joint attraction update preserves the existing fixed-alpha path."""
    model, sampler, values, _, cuts = make_case("prior")
    before = sampler.rng.bit_generator.state
    update_joint_alpha(model, values, cuts, sampler, step=0, burnin=100)
    assert sampler.rng.bit_generator.state == before
    assert sampler.alpha_joint_proposals == 0
    assert sampler.alpha_joint_tuning_steps == 0
