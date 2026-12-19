"""Protect bootstrap checkpointing, saturation handling and failure denominators."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import toytree
from validation.pcm_inference import correlated_validation as study


def test_saturated_independent_null_generator_has_correct_stationary_frequencies():
    """Closed binary transitions avoid enormous event loops without rate clipping."""
    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(8000)) + ");")
    q = np.array(
        [[0, 1e8, 3e8, 0], [4e8, 0, 0, 3e8], [2e8, 0, 0, 1e8], [0, 2e8, 4e8, 0.0]]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    states = study.independent_endpoints(
        tree, q, np.array([1.0, 0, 0, 0]), np.random.default_rng(14)
    )
    expected = np.kron([0.4, 0.6], [0.8, 0.2])
    frequencies = np.bincount(states[: tree.ntips], minlength=4) / tree.ntips
    np.testing.assert_allclose(frequencies, expected, atol=0.02)


def test_bootstrap_checkpoints_and_failed_draw_probability_bounds(
    tmp_path, monkeypatch
):
    """Retain failed draws in p-value bounds and replay checkpoints without fitting."""
    tree = toytree.tree("(a:.2,b:.3);")
    data = pd.DataFrame({"X1": [0, 1], "X2": [1.0, np.nan]})
    q = np.array(
        [[0, 0.2, 0.3, 0], [0.4, 0, 0, 0.3], [0.5, 0, 0, 0.2], [0, 0.5, 0.4, 0.0]]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    fits = {"independent": SimpleNamespace(qmatrix=q)}
    prior = np.full(4, 0.25)
    values = iter([2.0, None, 0.0])

    def fake_pair(*args):
        return None, [], next(values)

    monkeypatch.setattr(study, "fit_pair", fake_pair)
    task = {"path": str(tmp_path / "fresh-cache" / "task.json")}
    result = study.bootstrap_comparison(
        tree, data, fits, 1.0, prior, np.random.SeedSequence(11), task, 3
    )
    assert result["failed"] == 1 and result["exceedances"] == 1
    assert result["pvalue"] is None and result["pvalue_bounds"] == [0.5, 0.75]

    def forbidden_refit(*args):
        raise AssertionError("Checkpoint replay must not fit again.")

    monkeypatch.setattr(study, "fit_pair", forbidden_refit)
    replay = study.bootstrap_comparison(
        tree, data, fits, 1.0, prior, np.random.SeedSequence(11), task, 3
    )
    assert replay == result
    fits["independent"].qmatrix = q * 2
    with pytest.raises(RuntimeError, match="null parameters"):
        study.bootstrap_comparison(
            tree, data, fits, 1.0, prior, np.random.SeedSequence(11), task, 3
        )


def test_calibration_retains_selected_outer_task_failures():
    """A failed selected dataset leaves the possible-rejection bound unresolved."""
    group = [
        dict(task=dict(replicate=0, ntips=24), error="fit failed"),
        dict(
            task=dict(replicate=1, ntips=24),
            bootstrap=dict(nsims=9, failed=0, pvalue=0.5, pvalue_bounds=[0.5, 0.5]),
        ),
        dict(task=dict(replicate=2, ntips=24)),
    ]
    result = study.score_correlated(group)["bootstrap_pilot"]
    assert result["n_selected"] == 2
    assert result["n_complete"] == 1
    assert result["missing_outer_results"] == 1
    assert result["definite_rejections"] == 0
    assert result["possible_rejections"] == 1
