"""Study selection, failure accounting and score-only execution checks."""

import json
from pathlib import Path

from validation.pcm_inference import threshold_ou_joint_study as study


def test_selection_contains_original_extended_failures_and_shared_seeds(tmp_path):
    """All eight historical failures are retained, with equally seeded controls."""
    tasks = study.tasks_for(tmp_path, {"sha256": "test"}, "confirmation")
    assert len(tasks) == 32
    paired = {}
    for task in tasks:
        paired.setdefault(task["dataset"], []).append(task)
        assert task["nsteps"] == 20000 and task["burnin"] == 5000
    failures = {
        "single-002",
        "single-003",
        "single-004",
        "single-005",
        "regime-000",
        "regime-001",
        "regime-003",
        "regime-005",
    }
    assert failures <= paired.keys()
    for first, second in paired.values():
        assert {first["sampler"], second["sampler"]} == {"gibbs", "blocked"}
        assert first["generation_seed"] == second["generation_seed"]
        assert first["fitting_seed"] == second["fitting_seed"]


def test_score_keeps_failed_and_missing_fits_without_fitting(tmp_path, monkeypatch):
    """Scoring records failures explicitly and cannot invoke a production fit."""

    def forbidden(*args, **kwargs):
        raise AssertionError("scoring must not refit")

    monkeypatch.setattr(study, "fit_task", forbidden)
    tasks = study.tasks_for(tmp_path, {"sha256": "test"}, "quick")[:2]
    failed = dict(task=tasks[0], complete=False, converged=False, error="failed")
    Path(tasks[0]["path"]).write_text(json.dumps(failed))
    output = tmp_path / "score.json"
    study.score(dict(tasks=tasks, mode="quick", source={}), tmp_path, output)
    result = json.loads(output.read_text())
    assert result["missing"] == [tasks[1]["id"]]
    assert result["totals"]["gibbs"]["complete"] == 0
    assert result["pairs"][tasks[0]["dataset"]]["gibbs"]["error"] == "failed"
    assert result["totals"]["gibbs"]["probability_passes"] == 0

    # A completed fit followed by a failed reconstruction has no probability
    # precision result; an absent table must not pass through all([]).
    failed_asr = dict(complete=True, converged=True, error="reconstruction failed")
    assert not study.diagnostics(failed_asr)["probabilities_passed"]
