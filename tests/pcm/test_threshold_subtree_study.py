"""Protect development/confirmation separation and conservative study selection."""

import json
from copy import deepcopy

import pytest

from validation.pcm_inference import threshold_subtree_study as study

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def test_development_panel_replays_tracked_inputs():
    """A fresh checkout does not require the earlier large draw cache."""
    cases = study.cases("development")
    assert [c["id"] for c in cases] == [f"confirmation/{i:03d}" for i in study.PANEL]
    assert len(cases) == 12
    for case in cases:
        tree, data, model = study.model_for(case, "size_balanced")
        assert tree.ntips == case["ntips"]
        assert model.nstates == len(case["labels"])
        assert len(data) == tree.nnodes


def test_confirmation_design_uses_disjoint_streams_without_generating_data(monkeypatch):
    """Design inspection only sees settings, never held-out observations."""
    monkeypatch.setattr(
        study, "generate_case", lambda identity, **kw: dict(id=identity, **kw)
    )
    rows = study.cases("confirmation")
    assert len(rows) == 32
    assert {r["n"] for r in rows} == {64, 128}
    assert {r["shape"] for r in rows} == {0, 1, 2, 3}
    assert {r["k"] for r in rows} == {2, 3, 4, 5}
    assert {r["fixed"] for r in rows} == {True, False}
    assert len({tuple(r["seed"]) for r in rows}) == 32


def example_records():
    """Construct complete paired outcomes with measured coordinate efficiencies."""
    rows = [
        dict(
            task=dict(variant=v),
            complete=True,
            converged=True,
            seconds=1.0,
            probability_diagnostics=dict(min_bulk_ess=e, undefined_mcse=0),
        )
        for v, e in [("gibbs", 500), ("uniform4", 600), ("size_balanced", 510)]
    ]
    report = dict(
        pairs=[
            dict(variant=v, minimum_bulk_ess_per_second_ratio=r)
            for v, r in [("uniform4", 1.4), ("size_balanced", 1.1)]
        ]
    )
    return rows, report


def test_selection_requires_coordinate_and_probability_improvement():
    """A coordinate gain alone cannot qualify a candidate for promotion."""
    rows, report = example_records()
    assert study.select(report, rows)["schedule"] == "uniform4"
    for bad in [None, 100.0]:
        changed = deepcopy(rows)
        changed[1]["probability_diagnostics"]["min_bulk_ess"] = bad
        choice = study.select(report, changed)
        assert choice["schedule"] == "single"
        if bad is None:
            assert choice["candidates"][0]["indicator_ratio"] is None
    rows[1]["probability_diagnostics"]["undefined_mcse"] = 1
    assert study.select(report, rows)["schedule"] == "single"


def test_selection_rejects_incomplete_or_less_converged_candidate():
    """Failed fits remain visible and cannot improve the aggregate by exclusion."""
    for key in ["complete", "converged"]:
        rows, report = example_records()
        rows[1][key] = False
        assert study.select(report, rows)["schedule"] == "single"


def test_cached_task_tampering_is_rejected(tmp_path):
    """A saved result with a different identity is not a reusable fit."""
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(dict(key="wrong", task={})))
    with pytest.raises(ValueError, match="identity mismatch"):
        study.fit_task(dict(path=str(path), key="expected", case={}, variant="gibbs"))


def test_incomplete_fit_without_probability_summary_is_retained():
    """A failed chain has no ancestral summary and cannot qualify a schedule."""
    rows, report = example_records()
    rows[1]["complete"] = False
    del rows[1]["probability_diagnostics"]
    report["pairs"][0]["minimum_bulk_ess_per_second_ratio"] = None
    choice = study.select(report, rows)
    assert choice["schedule"] == "single"
    assert choice["candidates"][0]["coordinate_ratio"] is None
