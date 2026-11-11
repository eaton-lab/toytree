"""Research schedules preserve targets, default streams and checkpoint identity."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from tests.pcm.test_threshold_execution import fit_case
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold.fit import _fit

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def fit_schedule(schedule, **kwargs):
    """Fit the small frozen-stream example under a fixed private schedule."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    model = ThresholdTreeModel(tree, pd.Series([0, 2, None], index=["a", "b", "c"]), 3)
    model._joint_move_schedule = schedule
    controls = dict(
        nchains=2, nsteps=110, burnin=21, thin=3, seed=17, sampler="blocked"
    )
    controls.update(kwargs)
    return _fit(model, **controls)


def test_both_move_schedule_retains_frozen_original_blocked_draws():
    """Splitting the moves must not alter the original both-move transition kernel."""
    path = (
        Path(__file__).parents[2]
        / "validation/pcm_inference/fixtures/threshold_blocked_v1.npz"
    )
    with np.load(path, allow_pickle=False) as fixture:
        for fit in (fit_schedule(("scale", "shift")), fit_case(sampler="blocked")):
            np.testing.assert_array_equal(
                fit.group_liability_draws, fixture["liabilities"]
            )
            np.testing.assert_array_equal(fit.threshold_draws, fixture["cuts"])


def test_empty_research_schedule_retains_the_gibbs_stream():
    """Disabled joint moves consume no random draws and reproduce the reference."""
    expected = fit_case(sampler="gibbs")
    actual = fit_schedule(())
    np.testing.assert_array_equal(
        expected.group_liability_draws, actual.group_liability_draws
    )
    np.testing.assert_array_equal(expected.threshold_draws, actual.threshold_draws)


@pytest.mark.parametrize("schedule", [(), ("scale",), ("shift",), ("scale", "shift")])
def test_schedules_resume_exactly_and_keep_distinct_provenance(tmp_path, schedule):
    """Disabled moves consume no RNG and persistent schedules cannot change mid-run."""
    expected = fit_schedule(schedule)
    fit_schedule(schedule, nsteps=83, storage_path=tmp_path, checkpoint_interval=7)
    actual = fit_schedule(
        schedule, storage_path=tmp_path, resume=True, seed=None, njobs=2
    )
    np.testing.assert_array_equal(
        expected.group_liability_draws, actual.group_liability_draws
    )
    np.testing.assert_array_equal(expected.threshold_draws, actual.threshold_draws)
    pd.testing.assert_frame_equal(expected.chain_diagnostics, actual.chain_diagnostics)
    assert actual.execution_provenance["experimental_joint_moves"] == list(schedule)
    assert (
        actual.chain_diagnostics.scale_proposals.tolist()
        == [110 if "scale" in schedule else 0] * 2
    )
    assert (
        actual.chain_diagnostics.shift_proposals.tolist()
        == [110 if "shift" in schedule else 0] * 2
    )
    different = ("shift",) if schedule != ("shift",) else ("scale",)
    with pytest.raises(ToytreeError, match="differs"):
        fit_schedule(different, storage_path=tmp_path, resume=True, seed=None)


@pytest.mark.parametrize(
    "schedule", [None, "shift", ["shift"], ("shift", "shift"), ("unknown",)]
)
def test_internal_schedules_are_validated_before_sampling(schedule):
    """Reject malformed research schedules before allocation or draws."""
    with pytest.raises(ToytreeError, match="schedule"):
        fit_schedule(schedule)
