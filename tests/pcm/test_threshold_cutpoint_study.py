"""Independent accuracy checks as ordered threshold gaps change."""

import numpy as np
import pandas as pd
import pytest
from scipy.special import log_ndtr

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.research.threshold._threshold_adaptive import (
    adaptive_prune_threshold,
)
from validation.pcm_inference.threshold_cutpoint_reference import (
    log_interval,
    star_target,
)


def test_independent_narrow_mass_has_correct_density_limit():
    """The reference's limiting mass is density times original interval width."""
    width = 1e-14
    means = np.array([-12.0, -0.3, 0.0, 4.0, 15.0])
    expected = np.log(width) - 0.5 * np.log(2 * np.pi) - 0.5 * means**2
    np.testing.assert_allclose(
        log_interval(0.0, width, means, 1.0), expected, atol=2e-13, rtol=0
    )
    assert log_interval(-np.inf, 0.7, 0.2, 1.3) == pytest.approx(
        log_ndtr(0.5 / 1.3), abs=1e-14
    )


@pytest.mark.parametrize("gap", [1e-12, 1e-14])
@pytest.mark.parametrize("stem", [0.0, 0.4])
@pytest.mark.threshold_research
def test_narrow_gap_evidence_survives_parent_standardization(gap, stem):
    """Subtracting a parent liability must not destroy an observed tiny width."""
    newick = (
        "(a:.2,b:.7,c:1.4);" if stem == 0 else f"((a:.2,b:.7,c:1.4):{stem},missing:.5);"
    )
    model = ThresholdTreeModel(
        toytree.tree(newick),
        pd.Series({"a": 0, "b": 1, "c": 2}),
        3,
        thresholds=[0.0, gap],
        priors=dict(root_mean=0.3, root_sd=1.2),
    )
    reference = star_target(
        [0.2, 0.7, 1.4], [0, 1, 2], [0.0, gap], mean=0.3, sd=np.sqrt(1.2**2 + stem)
    )
    study = adaptive_prune_threshold(model, max_seconds=10)
    assert study["stable"], study["reason"]
    assert study["result"].log_likelihood == pytest.approx(
        reference["log_likelihood"], abs=1e-7
    )


def test_reference_preserves_a_narrow_observed_root_interval():
    """Check zero-edge support against the independent Gaussian density limit."""
    width = 1e-14
    ref = star_target([0.0], [1], [0.0, width], mean=0.3, sd=1.2)
    expected = np.log(width / 1.2) - 0.5 * np.log(2 * np.pi) - 0.5 * (0.3 / 1.2) ** 2
    assert ref["log_likelihood"] == pytest.approx(expected, abs=1e-12)


@pytest.mark.threshold_research
def test_cutpoint_cache_scoring_and_missing_tasks(tmp_path, monkeypatch):
    """Score proposal pairs without refitting; retain bad and missing points."""
    import json

    from validation.pcm_inference import threshold_cutpoint_study as study
    from validation.pcm_inference.run_validation import write_json

    case = study.cases()[0]
    tasks = [
        dict(
            id=f"star/{i}",
            case=case,
            gap=gap,
            config={},
            path=str(tmp_path / f"fit-{i}.json"),
            identity=f"task-{i}",
        )
        for i, gap in enumerate([0.2, 0.20001])
    ]
    for task in tasks:
        study.evaluate_task(task)
    manifest, output = tmp_path / "manifest.json", tmp_path / "output.json"
    write_json(manifest, dict(tasks=tasks, plan=study.PLAN, config={}, provenance={}))

    def forbidden(*args, **kwargs):
        raise AssertionError("Scoring must not refit or recompute references")

    monkeypatch.setattr(study, "adaptive_prune_threshold", forbidden)
    monkeypatch.setattr(study, "case_target", forbidden)
    assert study.evaluate_task(tasks[0])["cached"]
    report = study.score_manifest(manifest, output)
    assert report["summary"]["passed_points"] == 2
    assert report["summary"]["passed_pairs"] == 1
    json.dumps(report)  # The CLI must also serialize the returned summary.

    path = tmp_path / "fit-1.json"
    saved = json.loads(path.read_text())
    saved["fit"]["log_likelihood"] += 0.01
    write_json(path, saved)
    report = study.score_manifest(manifest, output)
    assert report["summary"]["passed_points"] == 1
    assert report["summary"]["passed_pairs"] == 0
    path.unlink()
    report = study.score_manifest(manifest, output)
    assert report["summary"]["points"] == 2
    assert report["summary"]["missing"] == 1
    saved["identity"] = "wrong-input"
    write_json(path, saved)
    with pytest.raises(ValueError, match="identity"):
        study.score_manifest(manifest, output)
