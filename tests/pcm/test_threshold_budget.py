"""Bounded extensions preserve streams and never confuse completion with mixing."""

import importlib

import numpy as np
import pandas as pd
import pytest

import toytree
from tests.pcm.test_threshold_execution import assert_identical, fit_case
from toytree.pcm.src.threshold import _threshold_sampler as kernel
from toytree.utils import ToytreeError

module = importlib.import_module("toytree.pcm.src.threshold.fit_discrete_threshold_mcmc")


def test_budget_extensions_equal_one_uninterrupted_chain(tmp_path):
    """Nonaligned extensions retain burnin/thinning and clip exactly at the cap."""
    with pytest.warns(UserWarning, match="max_steps_reached"):
        result = fit_case(
            nsteps=83,
            max_steps=137,
            extension_steps=29,
            storage_path=tmp_path,
            checkpoint_interval=13,
        )
    assert_identical(result, fit_case(nsteps=137))
    assert result.run_history.nsteps.tolist() == [83, 112, 137]
    assert result.stopping_reason == "max_steps_reached"
    assert result.sampler_settings["max_steps"] == 137
    assert result.probability_diagnostics is None


def test_budget_stops_at_first_passing_checkpoint(tmp_path, monkeypatch):
    """Control only the stopping signal to test the controller independently."""
    real = module._fit

    def passing(*args, **kwargs):
        result = real(*args, **kwargs)
        result.converged = True
        return result

    monkeypatch.setattr(module, "_fit", passing)
    result = fit_case(nsteps=83, max_steps=200, storage_path=tmp_path)
    assert result.stopping_reason == "diagnostics_passed"
    assert result.run_history.nsteps.tolist() == [83]


def test_budget_stops_on_failure_without_retry(tmp_path, monkeypatch):
    """A failed sweep is inspectable; an automatic retry must not hide defects."""

    def fail(*args):
        raise ToytreeError("controlled numerical failure")

    monkeypatch.setattr(kernel, "_sweep", fail)
    with pytest.warns(UserWarning, match="sampling_failed"):
        result = fit_case(nsteps=83, max_steps=200, storage_path=tmp_path)
    assert not result.complete
    assert result.run_history.nsteps.tolist() == [83]
    assert result.summary["mean"].isna().all()


def test_budget_resume_keeps_rng_and_previous_views(tmp_path):
    """Bounded sampling can start from an existing durable generation."""
    first = fit_case(nsteps=83, storage_path=tmp_path)
    before = first.group_liability_draws.copy()
    with pytest.warns(UserWarning, match="max_steps_reached"):
        result = fit_case(
            nsteps=110,
            max_steps=137,
            storage_path=tmp_path,
            seed=None,
            resume=True,
            njobs=2,
        )
    assert_identical(result, fit_case(nsteps=137))
    np.testing.assert_array_equal(first.group_liability_draws, before)


def test_probability_monitor_matches_reconstruction(tmp_path):
    """Ancestral indicators use paired liabilities/cuts and the same diagnostics."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    data = pd.Series([0, 2, None], index=["a", "b", "c"])
    with pytest.warns(UserWarning, match="max_steps_reached"):
        fit = tree.pcm.fit_discrete_threshold_mcmc(
            data,
            3,
            nchains=2,
            nsteps=100,
            burnin=20,
            seed=74,
            max_steps=100,
            max_probability_mcse=0.02,
            storage_path=tmp_path,
        )
    with pytest.warns(UserWarning, match="mixing"):
        anc = tree.pcm.infer_ancestral_states_discrete_threshold(data, 3, model_fit=fit)
    for node in range(tree.ntips, tree.nnodes):
        expected = anc["probability_diagnostics"].loc[node]
        actual = fit.probability_diagnostics.loc[fit.node_groups[node]]
        pd.testing.assert_frame_equal(actual, expected)
    assert not fit.run_history.probability_passed.iloc[-1]


def test_unvisited_probabilities_do_not_pass_even_when_coordinates_pass(
    tmp_path, monkeypatch
):
    """A rare event never seen is not a known zero with zero simulation error."""
    real = module._fit

    def passing(*args, **kwargs):
        result = real(*args, **kwargs)
        result.converged = True
        return result

    monkeypatch.setattr(module, "_fit", passing)
    tree = toytree.tree("((a:1,b:1):1,c:1);")
    with pytest.warns(UserWarning, match="max_steps_reached"):
        result = tree.pcm.fit_discrete_threshold_mcmc(
            pd.Series(dtype=float),
            3,
            thresholds=[0, 100],
            nchains=2,
            nsteps=100,
            burnin=20,
            seed=14,
            max_steps=100,
            max_probability_mcse=0.1,
            storage_path=tmp_path,
        )
    assert result.converged
    assert "Ancestral probability checks did not pass" in result.sampler_message
    assert result.run_history.unassessed_probabilities.iloc[-1] > 0
    assert (result.probability_diagnostics.status == "unvisited_or_unmoving").any()


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(max_steps=100),
        dict(max_steps=True),
        dict(max_steps=110.5),
        dict(max_steps=137, extension_steps=0),
        dict(max_steps=137, extension_steps=True),
        dict(max_steps=137, max_probability_mcse=0),
        dict(max_steps=137, max_probability_mcse=0.5),
        dict(max_steps=137, max_probability_mcse=np.nan),
        dict(max_steps=137, max_probability_mcse=True),
        dict(extension_steps=100),
        dict(max_probability_mcse=0.02),
    ],
)
def test_invalid_budget_is_rejected_before_creating_storage(tmp_path, kwargs):
    """Invalid controls cannot create or modify a checkpoint store."""
    with pytest.raises(ToytreeError):
        fit_case(storage_path=tmp_path / "new", **kwargs)
    assert not (tmp_path / "new").exists()


def test_budget_requires_durable_storage():
    """Automatic extension always leaves a resumable persistent result."""
    with pytest.raises(ToytreeError, match="requires storage_path"):
        fit_case(max_steps=200)


def test_single_node_probability_monitor_includes_observed_root(tmp_path):
    """A one-node tree has no internal-node slice but still has a root category."""
    tree = toytree.tree("a;")
    with pytest.warns(UserWarning, match="max_steps_reached"):
        result = tree.pcm.fit_discrete_threshold_mcmc(
            pd.Series([1], index=["a"]),
            2,
            nchains=2,
            nsteps=60,
            burnin=20,
            seed=3,
            max_steps=60,
            max_probability_mcse=0.02,
            storage_path=tmp_path,
        )
    assert result.run_history.probability_passed.iloc[0]
    assert result.probability_diagnostics.fixed.all()
    assert "stopping_reason='max_steps_reached'" in repr(result)


def test_real_passing_diagnostics_stop_without_extension(tmp_path):
    """An independently sampled half-Normal root has adequate effective samples."""
    tree = toytree.tree("(a:0,b:0);")
    result = tree.pcm.fit_discrete_threshold_mcmc(
        pd.Series([1, 1], index=["a", "b"]),
        2,
        nchains=4,
        nsteps=1200,
        burnin=200,
        seed=1903,
        max_steps=3000,
        extension_steps=500,
        max_probability_mcse=0.02,
        storage_path=tmp_path,
    )
    assert result.complete and result.converged
    assert result.stopping_reason == "diagnostics_passed"
    assert result.run_history.nsteps.tolist() == [1200]
    assert result.run_history.probability_passed.iloc[0]
    assert result.probability_diagnostics.fixed.all()


def test_reconstruction_forwards_bounded_controls(tmp_path):
    """The convenience reconstruction call retains its existing result contract."""
    tree = toytree.tree("(a:0,b:0);")
    result = tree.pcm.infer_ancestral_states_discrete_threshold(
        pd.Series([1, 1], index=["a", "b"]),
        2,
        nchains=4,
        nsteps=1200,
        burnin=200,
        seed=1903,
        max_steps=3000,
        extension_steps=500,
        max_probability_mcse=0.02,
        storage_path=tmp_path,
    )
    assert result["model_fit"].stopping_reason == "diagnostics_passed"
    assert result["probability_diagnostics"].fixed.all()
    assert set(result) == {"model_fit", "data", "probability_diagnostics"}
