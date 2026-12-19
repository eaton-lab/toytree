"""Prespecified comparison selection and honest score-only failure accounting."""

import json
from pathlib import Path

from validation.pcm_inference import threshold_ou_alpha_study as study
from validation.pcm_inference import threshold_probability_mean_study as calibration


def test_panels_are_paired_and_independent(tmp_path):
    """Fresh streams differ from development while both arms retain each dataset."""
    panels = {
        p: study.tasks_for(tmp_path, {"sha256": "test"}, "confirmation", p)
        for p in study.PANELS
    }
    for tasks in panels.values():
        assert len(tasks) == 32
        for a, b in zip(tasks[::2], tasks[1::2]):
            assert a["dataset"] == b["dataset"]
            assert a["generation_seed"] == b["generation_seed"]
            assert a["fitting_seed"] == b["fitting_seed"]
            assert {a["variant"], b["variant"]} == set(study.VARIANTS)
            assert a["nsteps"] == b["nsteps"] == 20000
    assert not (
        {t["generation_seed"] for t in panels["development"]}
        & {t["generation_seed"] for t in panels["independent"]}
    )


def test_ablation_restores_kernel_after_failed_task(monkeypatch):
    """A baseline task cannot disable the extra move in a later candidate task."""
    from toytree.pcm.src.threshold import _threshold_ou_sampler as kernel

    original = kernel.update_joint_alpha

    def fail(task):
        assert kernel.update_joint_alpha is study._omit_alpha
        raise RuntimeError("controlled failure")

    monkeypatch.setattr(study, "fit_task", fail)
    import pytest

    with pytest.raises(RuntimeError, match="controlled failure"):
        study.run_task(dict(variant="means_only"))
    assert kernel.update_joint_alpha is original


def test_comparison_score_retains_missing_and_failed_tasks(tmp_path, monkeypatch):
    """Missing or failed fits cannot be classified as passing probability checks."""

    def forbidden(*args, **kwargs):
        raise AssertionError("Scoring must not fit")

    monkeypatch.setattr(study, "fit_task", forbidden)
    tasks = study.tasks_for(tmp_path, {"sha256": "test"}, "quick", "development")[:2]
    Path(tasks[0]["path"]).write_text(
        json.dumps(
            dict(task=tasks[0], complete=False, converged=False, error="controlled")
        )
    )
    output = tmp_path / "report.json"
    study.score(
        dict(tasks=tasks, panel="development", mode="quick", source={}),
        tmp_path,
        output,
    )
    result = json.loads(output.read_text())
    assert result["missing"] == [tasks[1]["id"]]
    assert result["totals"]["means_only"]["probability_passes"] == 0
    assert result["totals"]["means_only"]["complete"] == 0


def test_probability_score_retains_missing_and_failed_tasks(tmp_path, monkeypatch):
    """A vacuous calibration report cannot pass, and scoring never starts chains."""

    def forbidden(*args, **kwargs):
        raise AssertionError("Scoring must not fit")

    monkeypatch.setattr(calibration, "fit_task", forbidden)
    tasks = calibration.tasks_for(tmp_path, {"sha256": "test"})[:2]
    Path(tasks[0]["path"]).write_text(
        json.dumps(
            dict(task=tasks[0], complete=False, converged=False, error="controlled")
        )
    )
    output = tmp_path / "report.json"
    calibration.score(dict(tasks=tasks, source={}), {}, tmp_path, output)
    result = json.loads(output.read_text())
    assert not result["passed"]
    assert len(result["failures"]) == len(result["missing"]) == 1
