"""Score-only and cache safeguards for the adaptive threshold study."""

import json
from pathlib import Path

import pytest

from validation.pcm_inference import threshold_adaptive_study as study
from validation.pcm_inference.run_validation import write_json

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


@pytest.fixture
def saved_case(tmp_path):
    """Cache a real adaptive evaluation against an external R reference."""
    case = study.cases("references")[0]
    task = dict(
        identity="test-input", case=case, config={}, path=str(tmp_path / "fit.json")
    )
    assert study.evaluate_task(task)["status"] == "converged"
    manifest, output = tmp_path / "manifest.json", tmp_path / "report.json"
    write_json(manifest, dict(tasks=[task], config={}, provenance={}))
    return task, manifest, output


def test_score_and_cache_do_not_refit(saved_case, monkeypatch):
    """Scoring checks saved evidence, and cache hits do not invoke the engine."""
    task, manifest, output = saved_case

    def forbidden(*args, **kwargs):
        raise AssertionError("Unexpected numerical evaluation")

    monkeypatch.setattr(study, "adaptive_prune_threshold", forbidden)
    assert study.evaluate_task(task)["cached"]
    report = study.score_manifest(manifest, output)
    assert report["summary"]["references"]["accepted"] == 1


@pytest.mark.parametrize(
    "damage", ["tail", "resolution", "domain", "reference", "status"]
)
def test_scoring_rechecks_saved_accuracy_gates(saved_case, damage):
    """A stale stable=True flag cannot override a failed saved numerical check."""
    task, manifest, output = saved_case
    path = Path(task["path"])
    record = json.loads(path.read_text())
    if damage == "tail":
        record["result"]["diagnostics"]["log_relative_tail_proxy"] = 0
    elif damage == "resolution":
        record["evaluations"][-1]["probability_change"] = 0.1
    elif damage == "domain":
        record["domain_change"]["loglik_change"] = 0.1
    elif damage == "reference":
        record["result"]["log_likelihood"] += 0.1
    else:
        record["status"] = "budget_exhausted"
    write_json(path, record)
    report = study.score_manifest(manifest, output)
    assert report["summary"]["references"]["accepted"] == 0


def test_missing_and_mismatched_cache_are_not_successes(saved_case):
    """Retain missing tasks in the denominator and reject mismatched identities."""
    task, manifest, output = saved_case
    path = Path(task["path"])
    record = json.loads(path.read_text())
    path.unlink()
    report = study.score_manifest(manifest, output)
    assert report["summary"]["references"]["missing"] == 1
    assert report["summary"]["references"]["accepted"] == 0
    record["identity"] = "different scientific input"
    write_json(path, record)
    with pytest.raises(ValueError, match="identity"):
        study.score_manifest(manifest, output)


def test_independent_audit_uses_saved_fit_and_cli_paths(saved_case, monkeypatch):
    """The scalar audit accepts CLI strings and never invokes production fitting."""
    from validation.pcm_inference.threshold_adaptive_audit import audit

    task, manifest, output = saved_case

    def forbidden(*args, **kwargs):
        raise AssertionError("Unexpected numerical evaluation")

    monkeypatch.setattr(study, "adaptive_prune_threshold", forbidden)
    report = audit(str(manifest), str(output))
    assert report["summary"] == {"cases": 1, "passed": 1}
    assert json.loads(output.read_text())["summary"] == report["summary"]

    path = Path(task["path"])
    record = json.loads(path.read_text())
    record["identity"] = "unrelated fit"
    write_json(path, record)
    with pytest.raises(ValueError, match="identity"):
        audit(str(manifest), str(output))
