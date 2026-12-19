"""Optional generic runner: analytic regression, isolation and failure semantics."""

import subprocess
import sys

import numpy as np
import pytest

from toytree.pcm.src._shared._bayesian_nuts import NUTSTarget, optional_pyro, sample_nuts
from toytree.utils import ToytreeError


def test_optional_import_is_lazy_and_missing_backend_is_actionable():
    """Ordinary imports work when both optional dependencies are unavailable."""
    script = """
import sys, importlib.abc
class Block(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, *args):
        if fullname.split('.')[0] in ('torch', 'pyro'):
            raise ImportError('deliberately unavailable')
sys.meta_path.insert(0, Block())
import toytree
from toytree.pcm.src._shared._bayesian_nuts import optional_pyro
assert 'torch' not in sys.modules and 'pyro' not in sys.modules
try:
    optional_pyro()
except ImportError as e:
    assert 'pyro-ppl' in str(e) and 'ordinary ToyTree' in str(e)
else:
    raise AssertionError('optional dependency was required')
"""
    subprocess.run([sys.executable, "-c", script], check=True)


def gaussian_target():
    """Build a Gaussian regression independent of threshold code."""
    pytest.importorskip("pyro")
    _, torch = optional_pyro()
    design = np.column_stack([np.ones(8), np.linspace(-1, 1, 8)])
    response = np.array([-0.7, -0.1, -0.3, 0.5, 0.1, 0.9, 1.0, 1.6])
    covariance = 0.2 * np.eye(8) + 0.12 * np.ones((8, 8))
    precision = np.linalg.inv(covariance)
    posterior_cov = np.linalg.inv(design.T @ precision @ design + np.eye(2) / 4)
    posterior_mean = posterior_cov @ design.T @ precision @ response
    x, y, p = [
        torch.tensor(v, dtype=torch.float64) for v in (design, response, precision)
    ]

    def potential(position):
        beta = position["beta"]
        error = y - x @ beta
        return 0.5 * error @ p @ error + 0.125 * beta.square().sum()

    target = NUTSTarget(
        potential,
        lambda rng: {"beta": rng.normal(size=2)},
        {"beta": (2,)},
        {"model": "Gaussian regression"},
    )
    return target, posterior_mean, posterior_cov


def test_generic_gaussian_regression_matches_exact_posterior():
    """Means and covariance agree with independently solved Normal equations."""
    target, mean, cov = gaussian_target()
    fit = sample_nuts(
        target,
        num_chains=4,
        num_samples=1200,
        warmup_steps=300,
        seed=902,
        full_mass=True,
    )
    assert fit.complete and fit.converged
    draws = fit.draws["beta"]
    np.testing.assert_allclose(draws.mean((0, 1)), mean, atol=0.025)
    np.testing.assert_allclose(np.cov(draws.reshape(-1, 2).T), cov, atol=0.015)
    assert all(len(x) == 0 for x in fit.chains.divergences)


def test_repeatability_rng_restoration_and_shapes():
    """An optional fit neither changes global CPU RNG nor silently flattens blocks."""
    target, _, _ = gaussian_target()
    _, torch = optional_pyro()
    state = torch.random.get_rng_state().clone()
    kwargs = dict(num_chains=2, num_samples=20, warmup_steps=20, seed=901)
    first, second = sample_nuts(target, **kwargs), sample_nuts(target, **kwargs)
    assert first.complete
    assert torch.equal(state, torch.random.get_rng_state())
    np.testing.assert_array_equal(first.draws["beta"], second.draws["beta"])
    assert first.draws["beta"].shape == (2, 20, 2)
    assert len(set(first.chain_seeds)) == 2
    assert not first.converged


def test_failed_chain_retains_prefix_and_withholds_pooled_diagnostics():
    """A controlled numerical failure after warmup cannot look like convergence."""
    target, _, _ = gaussian_target()
    calls = 0
    original = target.potential_fn

    def failed(position):
        nonlocal calls
        calls += 1
        if calls == 400:
            raise ArithmeticError("deliberate numerical stop")
        return original(position)

    target = NUTSTarget(failed, target.initialize, target.shapes)
    fit = sample_nuts(target, num_chains=2, num_samples=300, warmup_steps=20, seed=901)
    assert not fit.complete and not fit.converged and fit.diagnostics.empty
    first = fit.chains.iloc[0]
    assert 0 < first.retained < 300
    assert first.failure["stage"] == "sampling"
    assert first.failure["position"] is not None
    assert np.isfinite(fit.draws["beta"][0, : first.retained]).all()
    assert np.isnan(fit.draws["beta"][0, first.retained :]).all()
    assert fit.chains.iloc[1].complete


def test_deadline_initialization_and_memory_failures_are_explicit():
    """Resource limits preserve failed-chain identity and avoid oversized allocation."""
    target, _, _ = gaussian_target()
    fit = sample_nuts(
        target, num_chains=2, num_samples=20, warmup_steps=0, seed=1, max_seconds=1e-12
    )
    assert not fit.complete
    assert set(fit.chains.stopping_reason) == {"time_limit"}
    with pytest.raises(ToytreeError, match="memory"):
        sample_nuts(target, max_draw_memory_mb=1e-9)


@pytest.mark.parametrize(
    "controls",
    [
        dict(num_chains=True),
        dict(num_samples=0),
        dict(warmup_steps=-1),
        dict(warmup_steps=True),
        dict(target_accept_prob=1),
        dict(full_mass="yes"),
        dict(max_tree_depth=16),
        dict(max_seconds=np.inf),
    ],
)
def test_invalid_controls_fail_before_dependency_import(controls):
    """Input validation does not require installing the optional backend."""
    target = NUTSTarget(lambda _: None, lambda _: {}, {})
    with pytest.raises(ToytreeError):
        sample_nuts(target, **controls)


def test_scalar_blocks_and_explored_depth_diagnostics():
    """The model-neutral runner preserves scalar shapes and measures work limits."""
    pytest.importorskip("pyro")
    target = NUTSTarget(
        lambda p: 0.5 * p["intercept"] ** 2,
        lambda rng: {"intercept": rng.normal()},
        {"intercept": ()},
    )
    fit = sample_nuts(
        target,
        num_chains=2,
        num_samples=20,
        warmup_steps=20,
        max_tree_depth=1,
        seed=901,
    )
    assert fit.complete
    assert fit.draws["intercept"].shape == (2, 20)
    assert (fit.chains.max_depth_observed == 1).all()
    assert (fit.chains.transitions_reaching_max_depth == 20).all()
