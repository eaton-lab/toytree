"""Release and archived-research test selections stay independently runnable."""

import os
import subprocess
import sys
from pathlib import Path

import pytest


@pytest.mark.parametrize(
    "selection,expected",
    [
        ([], {"test_supported"}),
        (["-m", "threshold_research"], {"test_archived"}),
        (["-m", ""], {"test_supported", "test_archived"}),
    ],
    ids=["release", "research", "all"],
)
def test_research_selection_can_be_overridden(tmp_path, selection, expected):
    """Explicit marker choices override the release default without losing tests."""
    sample = tmp_path / "test_selection_sample.py"
    sample.write_text(
        "import pytest\n"
        "def test_supported(): pass\n"
        "@pytest.mark.threshold_research\n"
        "def test_archived(): pass\n"
    )
    config = Path(__file__).resolve().parents[1] / "pyproject.toml"
    # The repository's config owns this check, independent of developer-specific
    # shell options or a surrounding xdist worker's current-test environment.
    env = os.environ.copy()
    env.pop("PYTEST_ADDOPTS", None)
    env.pop("PYTEST_CURRENT_TEST", None)
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "-c",
            str(config),
            "--collect-only",
            "-q",
            *selection,
            str(sample),
        ],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    collected = {
        line.rsplit("::", 1)[-1]
        for line in result.stdout.splitlines()
        if line.startswith("::") or "test_selection_sample.py::" in line
    }
    assert collected == expected, result.stdout + result.stderr
