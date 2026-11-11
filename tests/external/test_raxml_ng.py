"""External process contracts and an optional real RAxML-NG smoke test."""

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.external.src import raxml_ng as wrapper
from toytree.utils import ToytreeError


@pytest.fixture
def alignment():
    """Four named sequences for mocked process contracts."""
    return toytree.Alignment(
        {"a": "ACGTACGT", "b": "ACGTACGA", "c": "ACGAACGT", "d": "TCGTACGT"}
    )


@pytest.fixture
def fake_run(monkeypatch):
    """Produce RAxML-NG-style files without invoking an external executable."""
    monkeypatch.setattr(wrapper, "_binary", lambda path: "/bin/raxml-ng")
    commands = []

    def run(command, **kwargs):
        commands.append((command, kwargs))
        prefix = command[command.index("--prefix") + 1]
        outputs = {
            "bestTree": "((a:1,b:1):1,c:1,d:1);",
            "bestModel": "JC",
            "log": "Final LogLikelihood: -123.456\n",
        }
        if "--all" in command:
            n = int(command[command.index("--bs-trees") + 1])
            outputs["bootstraps"] = (outputs["bestTree"] + "\n") * n
            for metric in command[command.index("--bs-metric") + 1].split(","):
                outputs["support" + metric.upper()] = "((a:1,b:1)80:1,c:1,d:1);"
        for suffix, text in outputs.items():
            Path(f"{prefix}.raxml.{suffix}").write_text(text)
        return subprocess.CompletedProcess(command, 0, "run completed", "")

    monkeypatch.setattr(wrapper.subprocess, "run", run)
    return commands


def test_search_and_temporary_cleanup(alignment, fake_run):
    """Return usable results without dangling paths after temporary cleanup."""
    before = alignment.to_dict()
    out = toytree.external.raxml_ng_infer(alignment, seed=12)
    assert out["tree"].ntips == 4
    assert out["log_likelihood"] == -123.456
    assert out["model"] == "JC"
    assert out["workdir"] is None and out["files"] == {}
    assert out["support_metric"] is None
    assert out["bootstrap_trees"] == []
    assert not fake_run[0][1]["cwd"].exists()
    assert alignment.to_dict() == before
    assert "--search" in out["command"] and "--redo" not in out["command"]


@pytest.mark.parametrize("metric", ["fbp", "tbe", "fbp,tbe"])
def test_bootstrap_support(alignment, fake_run, tmp_path, metric):
    """Return both support types as proportions while retaining raw files."""
    out = wrapper.raxml_ng_infer(
        alignment, nreplicates=3, support_metric=metric, workdir=tmp_path
    )
    assert len(out["bootstrap_trees"]) == 3
    assert set(out["support_trees"]) == set(metric.split(","))
    for tree in out["support_trees"].values():
        assert tree[4].support == 0.8
        assert np.isnan(tree[-1].support)
    assert out["tree"] is out["support_trees"][metric.split(",")[0]]
    assert all(p.exists() for p in out["files"].values())
    assert (
        "80"
        in (
            tmp_path / f'result.raxml.support{metric.split(",")[0].upper()}'
        ).read_text()
    )


def test_starting_tree_and_phylip(alignment, fake_run, tmp_path):
    """Serialize matching starts and accept explicit PHYLIP input dialects."""
    source = tmp_path / "alignment.phy"
    alignment.write(source, format="phylip-relaxed-sequential")
    tree = toytree.tree("((a,b),c,d);")
    before = tree.write()
    out = wrapper.raxml_ng_infer(
        source, alignment_format="phylip-relaxed-sequential", starting_tree=tree
    )
    assert "--tree" in out["command"]
    assert tree.write() == before


@pytest.mark.parametrize(
    "kwargs",
    [
        {"threads": 0},
        {"threads": True},
        {"nreplicates": 1.2},
        {"seed": 0},
        {"timeout": float("nan")},
        {"timeout": -1},
        {"support_metric": "other"},
    ],
)
def test_invalid_controls(alignment, kwargs):
    """Reject invalid run controls before looking for a binary."""
    with pytest.raises(ToytreeError):
        wrapper.raxml_ng_infer(alignment, **kwargs)


def test_missing_binary(alignment, monkeypatch):
    """Missing optional executable yields an actionable error."""
    monkeypatch.setattr(wrapper.shutil, "which", lambda name: None)
    with pytest.raises(ToytreeError, match="binary_path"):
        wrapper.raxml_ng_infer(alignment)


def test_nonempty_workdir(alignment, fake_run, tmp_path):
    """Protect preexisting output files."""
    marker = tmp_path / "keep.txt"
    marker.write_text("unchanged")
    with pytest.raises(ToytreeError, match="empty directory"):
        wrapper.raxml_ng_infer(alignment, workdir=tmp_path)
    assert marker.read_text() == "unchanged"
    assert not fake_run


def test_mismatched_start(alignment, fake_run):
    """Reject a start that cannot represent the alignment taxa."""
    with pytest.raises(ToytreeError, match="match alignment"):
        wrapper.raxml_ng_infer(alignment, starting_tree=toytree.tree("((a,b),c,x);"))
    assert not fake_run


@pytest.mark.parametrize("failure", ["exit", "timeout", "missing", "malformed"])
def test_process_failures(alignment, fake_run, monkeypatch, failure):
    """Surface executable failures, timeouts, and invalid output."""
    original = wrapper.subprocess.run
    directories = []

    def run(command, **kwargs):
        directories.append(kwargs["cwd"])
        if failure == "exit":
            return subprocess.CompletedProcess(command, 1, "", "bad model")
        if failure == "timeout":
            raise subprocess.TimeoutExpired(command, 1, output="partial output")
        result = original(command, **kwargs)
        path = kwargs["cwd"] / "result.raxml.bestTree"
        if failure == "missing":
            path.unlink()
        else:
            path.write_text("((a,b),c,x);")
        return result

    monkeypatch.setattr(wrapper.subprocess, "run", run)
    with pytest.raises(ToytreeError):
        wrapper.raxml_ng_infer(alignment, timeout=1)
    assert not directories[0].exists()


@pytest.mark.integration
def test_real_raxml_ng(tmp_path):
    """Exercise installed RAxML-NG search and both support-file formats."""
    if shutil.which("raxml-ng") is None:
        pytest.skip("RAxML-NG is not installed")
    alignment = toytree.rtree.unittree(5, seed=3).pcm.simulate_sequence_alignment(
        300, seed=4, return_type="alignment"
    )
    out = wrapper.raxml_ng_infer(
        alignment,
        model="JC",
        starting_tree="pars{1}",
        nreplicates=2,
        support_metric="fbp,tbe",
        seed=123,
        workdir=tmp_path,
        timeout=30,
    )
    assert out["tree"].ntips == 5
    assert np.isfinite(out["log_likelihood"])
    assert out["version"]
    assert out["elapsed_seconds"] > 0
    assert len(out["bootstrap_trees"]) == 2
    assert set(out["support_trees"]) == {"fbp", "tbe"}
    for tree in out["support_trees"].values():
        assert all(0 <= n.support <= 1 for n in tree if np.isfinite(n.support))


def test_single_metric_legacy_output(alignment, fake_run, monkeypatch, tmp_path):
    """Accept the single-metric support filename used by older binaries."""
    original = wrapper.subprocess.run

    def run(command, **kwargs):
        result = original(command, **kwargs)
        directory = kwargs["cwd"]
        (directory / "result.raxml.supportFBP").rename(
            directory / "result.raxml.support"
        )
        return result

    monkeypatch.setattr(wrapper.subprocess, "run", run)
    out = wrapper.raxml_ng_infer(
        alignment, nreplicates=2, workdir=tmp_path / "run with spaces"
    )
    assert out["tree"][4].support == 0.8
    assert "result.raxml.support" in out["files"]
