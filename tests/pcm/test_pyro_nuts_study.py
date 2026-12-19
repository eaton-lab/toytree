"""Cache identities and score-only reuse for the optional NUTS experiment."""

import json

import pytest

from validation.pcm_inference import pyro_nuts_study as study
from validation.pcm_inference.run_validation import write_json

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def test_saved_fit_scoring_retains_missing_cases_without_refitting(
    tmp_path, monkeypatch
):
    """Score-only consumes persisted draws and preserves the planned denominator."""
    pytest.importorskip("pyro")
    case = study.cases("one")[0]
    task = dict(
        id="one/pyro_nuts",
        case=case,
        backend="pyro_nuts",
        seed=3,
        controls=dict(nchains=2, nsteps=40, burnin=20, thin=1),
        nuts_controls=dict(max_seconds=20.0),
        identity="saved-test",
        path=str(tmp_path / "task.json"),
    )
    assert study.evaluate_task(task)["complete"]
    target = study.reference(case)

    def forbidden(*args, **kwargs):
        raise AssertionError("Score-only must not sample or integrate references")

    monkeypatch.setattr(study, "sample_threshold_nuts", forbidden)
    monkeypatch.setattr(study, "reference", forbidden)
    assert study.evaluate_task(task)["cached"]
    manifest = tmp_path / "manifest.json"
    write_json(
        manifest,
        dict(
            plan=study.PLAN,
            controls=task["controls"],
            nuts_controls=task["nuts_controls"],
            provenance={},
            references={case["id"]: target},
            tasks=[
                task,
                dict(task, id="missing/pyro_nuts", path=str(tmp_path / "missing.json")),
            ],
        ),
    )
    report = study.score_manifest(manifest, tmp_path / "report.json")
    assert report["summary"]["pyro_nuts"]["cases"] == 2
    assert report["summary"]["pyro_nuts"]["complete"] == 1
    assert report["cases"][1]["error"] == "missing task"
    assert not report["cases"][0]["converged"]
    path = tmp_path / "task.json"
    record = json.loads(path.read_text())
    record["identity"] = "wrong"
    write_json(path, record)
    with pytest.raises(ValueError, match="identity mismatch"):
        study.score_manifest(manifest, tmp_path / "report.json")
