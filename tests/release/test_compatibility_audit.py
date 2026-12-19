"""A historical audit must not silently load the working checkout instead."""

import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("griffe", reason="Static compatibility audit needs the docs extra")

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "compatibility_audit",
    ROOT / "validation/release_4_0/compatibility_audit.py",
)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def test_inventory_uses_only_requested_sources_even_from_checkout(
    tmp_path, monkeypatch
):
    package = tmp_path / "toytree"
    package.mkdir()
    (package / "__init__.py").write_text(
        '__all__ = ["historical_only", "missing"]\n'
        "def historical_only(value=1):\n    return value\n"
    )
    monkeypatch.chdir(ROOT)
    result = audit.inventory(tmp_path, ["toytree"])
    assert list(result["objects"]) == ["toytree.historical_only"]
    assert list(result["unresolved"]) == ["toytree.missing"]
    assert (
        result["objects"]["toytree.historical_only"]["parameters"][0]["default"] == "1"
    )


def test_all_removed_names_have_reviewed_dispositions():
    report = json.loads(
        (ROOT / "validation/release_4_0/compatibility.json").read_text()
    )
    reviewed = json.loads(
        (ROOT / "validation/release_4_0/reviewed-removals.json").read_text()
    )
    assert set(report["removed"]) == set(reviewed)
    assert not report["candidate_unresolved"]
    assert all(value["action"] for value in reviewed.values())


def test_baseline_version_label_alone_is_not_accepted(tmp_path, monkeypatch):
    def git(*args):
        return subprocess.run(
            ["git", *args], cwd=tmp_path, check=True, capture_output=True, text=True
        )

    git("init")
    git("config", "user.name", "Audit test")
    git("config", "user.email", "audit-test@example.invalid")
    package = tmp_path / "toytree"
    package.mkdir()
    source = package / "__init__.py"
    source.write_text('__version__ = "3.0.11"\n')
    # Keep identical file bytes across platforms; Git must not rewrite CRLF.
    git("config", "core.autocrlf", "false")
    git("add", "toytree")
    git("commit", "-m", "historical fixture")
    git("tag", "3.0.11")
    monkeypatch.setattr(audit, "ROOT", tmp_path)
    assert (
        audit.verify_baseline(tmp_path, ["git"])
        == git("rev-parse", "HEAD").stdout.strip()
    )
    source.write_text('__version__ = "3.0.11"\n# same version, different source\n')
    with pytest.raises(ValueError, match="differ from"):
        audit.verify_baseline(tmp_path, ["git"])
