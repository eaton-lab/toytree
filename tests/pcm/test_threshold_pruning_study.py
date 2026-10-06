"""Cache and score contracts for deterministic threshold validation studies."""

import json

import pytest

from validation.pcm_inference import threshold_pruning_study as study
from validation.pcm_inference.run_validation import write_json

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


@pytest.fixture
def saved_study(tmp_path):
    """Save six real evaluations of an independent R reference case."""
    case = study.reference_cases()[0]
    config = dict(orders=[32, 64, 128], tail_sds=[8.0, 10.0])
    tasks = []
    for order in config["orders"]:
        for tail in config["tail_sds"]:
            task = dict(
                identity=f"test-{order}-{tail}",
                case=case,
                config=dict(order=order, tail_sd=tail),
                path=str(tmp_path / f"{order}-{tail}.json"),
            )
            assert study.evaluate_task(task)["error"] is None
            tasks.append(task)
    manifest = tmp_path / "manifest.json"
    output = tmp_path / "report.json"
    write_json(
        manifest,
        dict(
            cases=[case],
            tasks=tasks,
            config=config,
            suite="references",
            mode="test",
            provenance={},
        ),
    )
    return manifest, output, tasks


def test_scoring_reuses_evaluations_and_preserves_identity(saved_study, monkeypatch):
    """Scoring and cache hits must work without calling the numerical engine."""
    manifest, output, tasks = saved_study

    def forbidden(*args, **kwargs):
        raise AssertionError("Scoring/cache hit unexpectedly evaluated a model.")

    monkeypatch.setattr(study, "prune_threshold", forbidden)
    assert study.evaluate_task(tasks[0])["cached"]
    report = study.score_manifest(manifest, output)
    assert report["summary"]["stable"] == 1
    assert report["cases"][0]["reference_passed"]
    assert json.loads(output.read_text())["summary"] == report["summary"]
    wrong = dict(tasks[0], identity="different scientific inputs")
    with pytest.raises(ValueError, match="identity"):
        study.evaluate_task(wrong)


def test_missing_evaluation_is_retained_and_not_approved(saved_study):
    """A missing saved task contributes a visible failure instead of disappearing."""
    manifest, output, tasks = saved_study
    study.Path(tasks[0]["path"]).unlink()
    report = study.score_manifest(manifest, output)
    assert report["summary"]["failed_evaluations"] == 1
    assert report["summary"]["stable"] == 0
    assert not report["cases"][0]["complete"]


def test_nonfinite_kernel_diagnostic_is_not_approved(saved_study):
    """JSON null from an overflowing diagnostic must fail, not crash, scoring."""
    manifest, output, tasks = saved_study
    path = study.Path(tasks[-1]["path"])
    record = json.loads(path.read_text())
    record["diagnostics"]["max_kernel_mass_error"] = None
    write_json(path, record)
    report = study.score_manifest(manifest, output)
    assert report["summary"]["stable"] == 0
    assert not report["cases"][0]["kernel_checks_passed"]


def test_cache_tampering_rejected_during_scoring(saved_study):
    """Scoring checks recorded scientific identities before comparing results."""
    manifest, output, tasks = saved_study
    path = study.Path(tasks[0]["path"])
    record = json.loads(path.read_text())
    record["identity"] = "different input"
    write_json(path, record)
    with pytest.raises(ValueError, match="identity"):
        study.score_manifest(manifest, output)
