"""Study archives remain scoreable without refitting or dropping failed checks."""

import json

import pytest

from validation.pcm_inference import threshold_root_study as study
from validation.pcm_inference.threshold_ou_study import write_json


def test_saved_fit_scoring_and_checksum(tmp_path, monkeypatch):
    """Retain a short nonconverged fit, reuse its archive, and reject corruption."""
    task = dict(
        id="tied-test",
        case="tied",
        panel="calibration",
        nsteps=100,
        burnin=30,
        fitting_seed=791,
        path=str(tmp_path / "tied-test.json"),
    )
    name, status = study.run_task(task)
    assert name == task["id"] and "complete=True" in status
    record = json.loads((tmp_path / "tied-test.json").read_text())
    assert record["complete"] and not record["converged"]
    target = study.reference_task("tied")[1]
    write_json(tmp_path / "references.json", {"tied": target})
    manifest = dict(tasks=[task], source={}, panel="calibration", mode="test")

    def forbidden(*args, **kwargs):
        raise AssertionError("Scoring must never fit")

    monkeypatch.setattr(study, "run_task", forbidden)
    output = tmp_path / "score.json"
    study.score(manifest, tmp_path, output)
    report = json.loads(output.read_text())
    assert report["totals"]["tasks"] == report["totals"]["complete"] == 1
    assert report["totals"]["coordinate_passes"] == 0
    assert len(report["calibration"]) == 6

    # A separate analysis can rebuild summaries while preserving fitted draws.
    from validation.pcm_inference.threshold_root_reanalysis import reprocess_one

    destination = tmp_path / "analysis"
    destination.mkdir()
    original_record = (tmp_path / "tied-test.json").read_bytes()
    identity, changes = reprocess_one(
        (task, str(tmp_path), str(destination), {"sha256": "test-analysis"})
    )
    assert identity == task["id"] and changes == []
    assert (tmp_path / "tied-test.json").read_bytes() == original_record
    assert (destination / "tied-test.npz").resolve() == tmp_path / "tied-test.npz"
    with (tmp_path / "tied-test.npz").open("ab") as stream:
        stream.write(b"changed")
    with pytest.raises(ValueError, match="checksum"):
        study.score(manifest, tmp_path, output)


def test_saved_regime_columns_follow_fitted_labels():
    """Clade-first order B,A must not be silently scored as A,B."""
    import numpy as np

    process = np.array([[[0.7, 4.0, -2.0], [1.1, 6.0, -4.0]]])
    record = dict(summary=[
        dict(quantity="optimum['B']", mean=5.0),
        dict(quantity="optimum['A']", mean=-3.0),
    ])
    quantities = study.saved_optimum_draws(record, process)
    np.testing.assert_array_equal(quantities["optimum['A']"], [[-2.0, -4.0]])
    np.testing.assert_array_equal(quantities["optimum['B']"], [[4.0, 6.0]])
    # Reordered columns with matching labels preserve the named quantities.
    permuted = study.saved_optimum_draws(
        dict(summary=list(reversed(record['summary']))), process[..., [0, 2, 1]]
    )
    for name in quantities:
        np.testing.assert_array_equal(quantities[name], permuted[name])
    with pytest.raises(ValueError, match="summary"):
        study.saved_optimum_draws(record, process[..., [0, 2, 1]])
    with pytest.raises(ValueError, match="columns"):
        study.saved_optimum_draws(dict(summary=record['summary'][:1]), process)
