"""Study manifests and score-only stages must preserve all empirical outcomes."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from validation.pcm_inference import threshold_ou_study as study


def test_task_manifest_counts_and_independent_streams(tmp_path):
    """Freeze both 128-dataset cohorts, 64 sensitivity fits and eight scaling fits."""
    args = SimpleNamespace(model="all", mode="confirmation", cache=tmp_path)
    tasks = study.build_tasks(args, {"sha256": "test"})
    assert len(tasks) == 328
    originals = [
        t for t in tasks if not t.get("sensitivity") and t["category"] != "scaling"
    ]
    assert len(originals) == 256
    assert len({t["generation_seed"] for t in originals}) == 256
    assert len({t["fitting_seed"] for t in originals}) == 256
    assert all(
        t["generation_seed"] != t["fitting_seed"] != t["scoring_seed"] for t in tasks
    )


@pytest.mark.parametrize("replicate", [2, 6, 11, 16])
def test_missingness_leaves_each_regime_observed(tmp_path, replicate):
    """Keep valid regime designs based on identity alone, without selecting states."""
    args = SimpleNamespace(model="regime", mode="confirmation", cache=tmp_path)
    task = next(
        t
        for t in study.build_tasks(args, {"sha256": "test"})
        if t["replicate"] == replicate and not t.get("sensitivity")
    )
    tree, data, k, settings, _, _ = study.generate(task)
    from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel

    settings.pop("model")
    model = OUThresholdTreeModel(tree, data, k, **settings)
    assert len(model.regime_labels) == 2


def test_score_only_never_generates_or_fits(tmp_path, monkeypatch):
    """Retain failed fits, missing tasks and nonconverged completed fits in reports."""
    tasks = []
    for i in range(3):
        path = tmp_path / f"task-{i}.json"
        task = dict(
            id=f"task-{i}",
            path=str(path),
            model="single",
            category="sbc",
            scoring_seed=i,
        )
        tasks.append(task)
        if i < 2:
            record = dict(
                id=task["id"],
                task=task,
                complete=i == 0,
                converged=False,
                truth={"alpha": 1.0},
                seconds=1.0,
                worker_peak_rss_mib=10.0,
            )
            if i == 1:
                record["error"] = "deliberately failed test fit"
            study.write_json(path, record)
    np.savez_compressed(
        tmp_path / "task-0.npz", alpha=np.arange(24.0).reshape(4, 6) / 10
    )
    monkeypatch.setattr(
        study, "generate", lambda *_: pytest.fail("generated in score stage")
    )
    monkeypatch.setattr(
        study, "fit_task", lambda *_: pytest.fail("refitted in score stage")
    )
    report = study.score(
        dict(tasks=tasks, source={}, spec={}), tmp_path / "report.json"
    )
    assert report["complete"] == 1
    assert report["converged"] == 0
    assert len(report["failures"]) == 1
    assert report["missing"] == ["task-2"]
    assert json.loads((tmp_path / "report.json").read_text())["groups"][0]["n"] == 1


def test_score_normalizes_units_and_keeps_unmoving_estimated_values(tmp_path):
    """Physical units cannot distort pooled errors or hide a stuck coordinate."""
    tasks = []
    for index, units in enumerate([1.0, 9.0]):
        path = tmp_path / f"scaled-{index}.json"
        task = dict(
            id=f"scaled-{index}",
            path=str(path),
            model="single",
            category="sbc",
            scoring_seed=10,
        )
        tasks.append(task)
        record = dict(
            id=task["id"],
            task=task,
            complete=True,
            converged=False,
            details=dict(units=units),
            truth=dict(alpha=1.0 / units, root_liability=0.0),
            summary=[
                dict(quantity="root_liability", fixed=True),
                dict(quantity="alpha", fixed=False),
            ],
        )
        study.write_json(path, record)
        np.savez_compressed(
            path.with_suffix(".npz"),
            alpha=np.full((4, 6), 2.0 / units),
            root_liability=np.zeros((4, 6)),
        )
    manifest = dict(tasks=tasks, source={}, spec={})
    report = study.score(manifest, tmp_path / "report.json")
    assert len(report["groups"]) == 1
    assert report["groups"][0]["n"] == 2
    assert report["groups"][0]["bias"] == 1.0
    assert report["groups"][0]["coverage90"] == 0.0
    # The cache can be copied to another path for scoring without rewriting fits.
    for task in tasks:
        task["path"] = "/old/remote/location/" + task["path"].rsplit("/", 1)[-1]
    relocated = study.score(manifest, tmp_path / "relocated.json", cache=tmp_path)
    assert study.clean(relocated["groups"]) == study.clean(report["groups"])


def test_archive_audit_retains_failures_and_checks_extension_prefix(tmp_path):
    """Changing even one original draw invalidates a claimed deterministic extension."""
    from validation.pcm_inference.audit_threshold_ou import audit

    tasks = []
    for identity, steps in [("single-000", 8), ("single-000-extended", 10)]:
        task = dict(
            id=identity,
            path=str(tmp_path / (identity + ".json")),
            model="single",
            category="sbc",
            scoring_seed=2,
            nsteps=steps,
            burnin=2,
            extended=identity.endswith("extended"),
        )
        tasks.append(task)
        record = dict(
            id=identity,
            task=task,
            complete=True,
            converged=False,
            details=dict(units=1.0),
            truth=dict(alpha=1.0),
            summary=[dict(quantity="alpha", fixed=False, rhat=1.2)],
        )
        study.write_json(task["path"], record)
        draws = np.tile(np.arange(steps - 2) / 4, (4, 1))
        np.savez_compressed(tmp_path / (identity + ".npz"), alpha=draws)
    study.write_json(
        tmp_path / "manifest.json",
        dict(tasks=tasks, source=dict(sha256="test"), spec={}),
    )
    report = audit(tmp_path, tmp_path / "audit.json")
    assert report["extensions"][0]["exact_original_draws"]
    assert not report["extensions"][0]["extended_converged"]
    assert all(panel["converged"] == 0 for panel in report["panels"])
    assert all(panel["max_rhat"] == 1.2 for panel in report["panels"])
    assert len(report["input_sha256"]) == 4
    draws[0, 0] += 0.01
    np.savez_compressed(tmp_path / "single-000-extended.npz", alpha=draws)
    with pytest.raises(ValueError, match="changed original draws"):
        audit(tmp_path, tmp_path / "audit-corrupt.json")
