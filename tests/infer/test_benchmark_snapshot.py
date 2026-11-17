"""A benchmark must compile the saved source, including imported helpers."""

import json
from pathlib import Path

import pytest

from validation.fast_search.benchmark_snapshot import prepare_snapshot


@pytest.fixture(autouse=True)
def numerical_versions(monkeypatch):
    """Snapshot bookkeeping does not need to import or compile an accelerator."""
    versions = {
        name: f"test-{name}-1" for name in ("numpy", "scipy", "numba", "llvmlite")
    }
    monkeypatch.setattr(
        "validation.fast_search.benchmark_snapshot.importlib.metadata.version",
        versions.__getitem__,
    )
    return versions


def test_source_bound_cache(tmp_path, monkeypatch, numerical_versions):
    """Source and configuration changes cannot reuse an existing snapshot."""
    monkeypatch.chdir(tmp_path)
    source = Path("toytree/infer/helper.py")
    source.parent.mkdir(parents=True)
    source.write_text("VERSION = 1\n")
    runners = Path("validation/fast_search")
    runners.mkdir(parents=True)
    for name in (
        "benchmark_snapshot.py",
        "complete_benchmark.py",
        "complete_worker.py",
        "reference_worker.R",
    ):
        (runners / name).write_text("# source\n")
    out = Path("results")
    settings = {"modes": ("fast", "phangorn"), "repetitions": 5}
    cache = prepare_snapshot(out, settings)
    assert Path(cache).is_absolute()
    assert not list(Path(cache).glob("*.nbc"))
    assert prepare_snapshot(out, settings) == cache
    record = (out / "implementation.json").read_text()
    assert "numba" in json.loads(record)["versions"]
    source.write_text("VERSION = 2\n")
    with pytest.raises(ValueError, match="snapshot changed"):
        prepare_snapshot(out, settings)
    assert (out / "implementation.json").read_text() == record
    assert prepare_snapshot(Path("fresh"), settings) != cache
    with pytest.raises(ValueError, match="snapshot changed"):
        prepare_snapshot(Path("fresh"), {**settings, "repetitions": 1})
    numerical_versions["numba"] = "test-numba-2"
    with pytest.raises(ValueError, match="snapshot changed"):
        prepare_snapshot(Path("fresh"), settings)


def test_refuse_unsnapshotted_results(tmp_path, monkeypatch):
    """Old measurements cannot be relabeled with a new source snapshot."""
    monkeypatch.chdir(tmp_path)
    Path("toytree").mkdir()
    runners = Path("validation/fast_search")
    runners.mkdir(parents=True)
    for name in (
        "benchmark_snapshot.py",
        "complete_benchmark.py",
        "complete_worker.py",
        "reference_worker.R",
    ):
        (runners / name).write_text("# source\n")
    out = Path("results")
    out.mkdir()
    (out / "old-result.json").write_text("{}")
    with pytest.raises(ValueError, match="must be empty"):
        prepare_snapshot(out, {})
