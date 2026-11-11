"""Marginal-density, conditional-augmentation and replay checks for the prototype."""

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad

import toytree
from tests.pcm.test_threshold_execution import assert_identical
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_sampler import TruncatedNormal, _initial_state
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold._threshold_collapsed import (
    CollapsedGeometry,
    collapsed_log_density,
)
from validation.pcm_inference.research.threshold.fit import _fit

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


@pytest.mark.parametrize("root", [None, 0.2])
def test_collapsed_density_equals_integrated_joint(root):
    """Numerically integrate original Gaussian edge densities, including constants."""
    tree = toytree.tree("((a:0,b:.8):.5,c:1.2);")
    model = ThresholdTreeModel(
        tree, pd.Series([1, 2], index=["a", "b"]), 3, root_state=root
    )
    values, logs, cuts = _initial_state(
        model, TruncatedNormal(np.random.default_rng(6))
    )
    geo = CollapsedGeometry(model)
    assert model.node_groups[0] in geo.retained  # Tip sharing an internal liability.
    bounds = model.intervals(cuts)

    def integrate(index):
        if index == len(geo.terminal):
            return np.exp(model.joint_log_density(values, logs))
        g = geo.terminal[index]

        def integrand(x):
            values[g] = x
            return integrate(index + 1)

        return quad(integrand, bounds[0][g], bounds[1][g], epsabs=1e-11)[0]

    expected = integrate(0)
    assert np.exp(collapsed_log_density(model, values, logs, geo)) == pytest.approx(
        expected, rel=2e-8
    )
    values[geo.terminal] = np.nan
    assert np.exp(collapsed_log_density(model, values, logs, geo)) == pytest.approx(
        expected, rel=2e-8
    )


def test_collapsed_parallel_resume_and_provenance(tmp_path):
    """The marginalized kernel replays exactly and cannot resume as ordinary Gibbs."""
    tree = toytree.tree("((a:0,b:.8):.5,c:1.2);")
    model = ThresholdTreeModel(tree, pd.Series([1, 2], index=["a", "b"]), 3)
    model._collapsed_terminal = True
    controls = dict(nchains=2, burnin=20, thin=3)
    expected = _fit(model, nsteps=137, seed=62, **controls)
    assert expected.complete
    _fit(model, nsteps=83, seed=62, storage_path=tmp_path, **controls)
    actual = _fit(
        model,
        nsteps=137,
        seed=None,
        njobs=2,
        storage_path=tmp_path,
        resume=True,
        **controls,
    )
    assert_identical(actual, expected)
    assert (
        actual.execution_provenance["experimental_collapsed_terminal"]
        == "terminal-slice-v1"
    )
    del model._collapsed_terminal
    with pytest.raises(ToytreeError, match="Cannot resume"):
        _fit(
            model, nsteps=150, seed=None, storage_path=tmp_path, resume=True, **controls
        )


@pytest.mark.parametrize(
    "sampler,flag", [("blocked", True), ("gibbs", "yes"), ("gibbs", False)]
)
def test_private_sampler_controls_rejected(sampler, flag):
    """Reject unsupported combinations before running a chain."""
    model = ThresholdTreeModel(toytree.tree("(a:1,b:1);"), pd.Series([0, 1]), 2)
    model._collapsed_terminal = flag
    with pytest.raises(ToytreeError, match="collapsed sampler"):
        _fit(model, 2, 100, 20, 1, 5, sampler=sampler)


@pytest.mark.parametrize("root", [None, 0.2])
def test_no_terminal_groups_after_contraction(root):
    """All-zero trees retain the root and still sample any free cuts."""
    model = ThresholdTreeModel(
        toytree.tree("(a:0,b:0);"), pd.Series(dtype=float), 4, root_state=root
    )
    model._collapsed_terminal = True
    fit = _fit(model, 2, 80, 20, 1, 513)
    assert fit.complete
    np.testing.assert_array_equal(
        fit.liability_draws[..., 0], fit.liability_draws[..., -1]
    )
