"""Study scoring preserves failed fits and reuses recorded tasks without refitting."""

import json
import sys

import pytest

from validation.pcm_inference import compare_threshold_samplers as study


def records(tmp_path):
    """Write paired incomplete fits with undefined uncertainty and fixed provenance."""
    tasks = []
    for sampler in ("gibbs", "blocked"):
        task = dict(
            case=dict(id="failed-case", cohort="stress", shape="star"),
            sampler=sampler,
            provenance={"source_sha256": "saved-original-source"},
        )
        task["key"] = study.digest(task)
        task["path"] = str(tmp_path / (task["key"] + ".json"))
        row = dict(
            key=task["key"],
            task=task,
            complete=False,
            converged=False,
            seconds=1,
            parameters={
                "root_liability": {
                    key: None for key in ("mean", "mcse_mean", "ess_bulk", "rhat")
                }
            },
            ancestral=[],
            calibration={},
            mixing={"max_rhat": None},
        )
        (tmp_path / (task["key"] + ".json")).write_text(json.dumps(row))
        tasks.append(task)
    return tasks


def test_score_only_uses_manifest_after_source_changes(tmp_path, monkeypatch):
    """A historical experiment can be scored with its own source provenance intact."""
    tasks = records(tmp_path)
    (tmp_path / "confirmation.manifest").write_text(json.dumps(tasks))
    output = tmp_path / "report.json"
    monkeypatch.setattr(study, "fit_task", lambda *_: pytest.fail("Unexpected refit"))
    monkeypatch.setattr(
        study, "make_tasks", lambda *_: pytest.fail("Replaced saved experiment")
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "study",
            "--stage",
            "score",
            "--cache",
            str(tmp_path),
            "--output",
            str(output),
        ],
    )
    study.main()
    report = json.loads(output.read_text())
    assert report["provenance"]["source_sha256"] == "saved-original-source"
    assert "scoring_provenance" in report
    assert report["cohorts"]["stress"]["blocked"]["complete"] == 0
    assert report["cohorts"]["stress"]["gibbs"]["n"] == 1
    assert report["pairs"][0]["parameters"]["root_liability"]["difference_mcse"] is None
    assert (
        report["speed_summary"]["stress"]["median_parameter_bulk_ess_per_second_ratio"]
        is None
    )


def test_score_rejects_missing_or_inconsistent_saved_tasks(tmp_path):
    """Incomplete task sets and changed inputs cannot masquerade as the experiment."""
    tasks = records(tmp_path)
    tasks[0]["case"]["id"] = "different"
    with pytest.raises(ValueError, match="provenance"):
        study.score(tasks)
    with pytest.raises(ValueError, match="paired tasks"):
        study.score(tasks[:1])
    tasks = records(tmp_path)
    (tmp_path / (tasks[0]["key"] + ".json")).unlink()
    with pytest.raises(ValueError, match="Missing task"):
        study.score(tasks)


def test_documentation_edits_do_not_invalidate_numerical_fit_cache(monkeypatch):
    """Documentation preserves fit identities; executable changes invalidate them."""
    from pathlib import Path

    before = study.source_provenance()["source_sha256"]
    read_text = Path.read_text

    def documentation(path, *args, **kwargs):
        text = read_text(path, *args, **kwargs)
        if path.name == "_threshold_model.py":
            text = text.replace("Shared contracts", "Expanded explanation of contracts")
            text += "\n# More explanation for developers.\n"
        return text

    monkeypatch.setattr(Path, "read_text", documentation)
    assert study.source_provenance()["source_sha256"] == before

    def executable(path, *args, **kwargs):
        text = documentation(path, *args, **kwargs)
        if path.name == "_threshold_model.py":
            text += "CACHE_TEST_CONSTANT = 1\n"
        return text

    monkeypatch.setattr(Path, "read_text", executable)
    assert study.source_provenance()["source_sha256"] != before
