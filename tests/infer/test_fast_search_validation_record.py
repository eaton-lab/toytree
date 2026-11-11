"""Performance summaries must retain cases whose reference process failed."""

import json
import runpy
import sys
from pathlib import Path

import pytest


@pytest.mark.parametrize("repetitions", [1, 5])
def test_summary_keeps_failed_and_missing_reference(tmp_path, monkeypatch, repetitions):
    """No phangorn output is required for a case to appear in the summary."""
    root = Path(__file__).resolve().parents[2]
    monkeypatch.chdir(root)
    case = json.loads(
        (root / "validation/fast_search/inputs/manifest.json").read_text()
    )[0]["dataset"]
    (tmp_path / f"{case}.tsv").write_text("dataset\n" + case + "\n")
    (tmp_path / "implementation.json").write_text(
        json.dumps({"repetitions": repetitions})
    )
    failure = {"timeout": True, "phase": "search", "limit_seconds": 300}
    (tmp_path / f"{case}-phangorn-0.failure.json").write_text(json.dumps(failure))
    monkeypatch.setattr(sys, "argv", ["check_complete", str(tmp_path)])
    runpy.run_module("validation.fast_search.check_complete", run_name="__main__")
    result = json.loads((tmp_path / "checked-summary.json").read_text())
    assert len(result["rows"]) == 3 * repetitions
    assert result["rows"][0]["failure"] == failure
    assert (
        sum(row.get("missing", False) for row in result["rows"]) == 3 * repetitions - 1
    )
    assert not result["primary_panel_complete"]
    assert not result["parity_established"]
    assert result["summary"][case]["phangorn"]["median_seconds"] is None
