"""Distance discovery, option validation, transport, and publication contracts."""

import io
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.cli._distance_cli import METRICS, QUARTET_SCORES
from toytree.cli.cli_distance import run_distance
from toytree.cli.subparsers import get_parser_distance

A = "((a:1,b:1):1,(c:1,d:1):1);"
B = "((a:1,c:1):1,(b:1,d:1):1);"


def run(extra=(), a=A, b=B):
    """Run parsed arguments through the CLI handler."""
    run_distance(get_parser_distance().parse_args(["-i", a, "-j", b, *extra]))


@pytest.mark.parametrize("metric", METRICS)
def test_api_parity(metric, capsys):
    """Every CLI metric calls an equivalent public method."""
    run(["-m", metric, "--json"])
    record = json.loads(capsys.readouterr().out)
    value = getattr(toytree.tree(A).distance, METRICS[metric]["method"])(
        toytree.tree(B)
    )
    if metric == "quartet-all":
        assert record["values"] == value.to_dict()
        assert type(record["values"]["Q"]) is int
    else:
        assert record["value"] == value


@pytest.mark.parametrize(
    "extra",
    [
        ["-m", "rfg_ms", "-n"],
        ["-m", "branch-score", "-n"],
        ["-m", "quartet", "-n"],
        ["-m", "quartet-all", "-n"],
        ["-s"],
        ["-q", "symmetric_difference"],
        ["-m", "quartet-all", "-q", "steel_and_penny"],
        ["--max-quartets", "100"],
        ["-F", "%s"],
        ["-F", "%g %g"],
        ["-F", "%.3g\n"],
    ],
)
def test_options_fail_before_input(extra, capsys):
    """Ineffective options and invalid formats are rejected before file reads."""
    with pytest.raises(ValueError):
        run(extra, "missing-first.nwk", "missing-second.nwk")
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("value", ["0", "-1", "nan", "1.5"])
def test_invalid_quartet_limit(value):
    """Quartet budgets must be positive integers."""
    with pytest.raises(SystemExit):
        get_parser_distance().parse_args(["--max-quartets", value])


def test_limit_boundaries_and_guard(monkeypatch, capsys):
    """Exact boundaries pass; over-budget requests never invoke enumeration."""
    run(["-m", "quartet", "--max-quartets", "1"])
    assert float(capsys.readouterr().out) == 1

    def fail(*args, **kwargs):
        pytest.fail("enumerated an over-budget tree")

    monkeypatch.setattr(toytree.distance, "get_treedist_quartet", fail)
    star = "(" + ",".join(f"t{i}" for i in range(72)) + ");"
    with pytest.raises(ValueError, match="1,028,790"):
        run(["-m", "quartet"], star, star)
    # Raising the limit changes the gate without allocating a million quartets.
    monkeypatch.setattr(toytree.distance, "get_treedist_quartet", lambda *a, **k: 0.0)
    run(["-m", "quartet", "--max-quartets", str(math.comb(72, 4))], star, star)
    assert float(capsys.readouterr().out) == 0


def test_undefined_json_and_formatting(capsys):
    """Missing ratios use standard JSON null and text nan; JSON ignores formats."""
    run(["-m", "quartet-all", "--json", "-F", "ignored"], "(a,b,c);", "(a,b,c);")
    text = capsys.readouterr().out

    def invalid(value):
        pytest.fail(f"nonstandard JSON constant: {value}")

    record = json.loads(text, parse_constant=invalid)
    assert all(record["values"][k] is None for k in QUARTET_SCORES)
    assert record["values"]["Q"] == 0 and type(record["values"]["Q"]) is int
    run(["-m", "quartet"], "(a,b,c);", "(a,b,c);")
    assert capsys.readouterr().out == "nan\n"
    run(["-F", "%.3f"])
    assert capsys.readouterr().out == "2.000\n"
    run(["-m", "quartet", "-q", "symmetric_divergence", "-s"])
    assert capsys.readouterr().out == "-1\n"


@pytest.mark.parametrize("side", ["implicit", "first", "second"])
def test_stdin_and_stdout_dash(side, monkeypatch, capsys):
    """Either tree can use stdin, but output dash always means stdout."""
    text = B if side == "second" else A
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(text.encode())))
    argv = {
        "implicit": ["-j", B],
        "first": ["--input", "-", "-j", B],
        "second": ["-i", A, "-j", "-"],
    }[side]
    run_distance(get_parser_distance().parse_args([*argv, "-o", "-"]))
    assert capsys.readouterr().out == "2\n"


def test_missing_or_double_stdin(capsys, monkeypatch):
    """Missing partners and ambiguous streams fail without reading input."""
    with pytest.raises(ValueError, match="second tree"):
        run_distance(get_parser_distance().parse_args([]))
    with pytest.raises(ValueError, match="only one"):
        run([], "-", "-")
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(A.encode())))
    with pytest.raises(ValueError, match="only one"):
        run_distance(get_parser_distance().parse_args(["-j", "-"]))
    assert capsys.readouterr().out == ""


def test_metadata_nexus_and_collection_warning(capsys):
    """Public parsing preserves translated names and accepts typed tree envelopes."""
    tree = toytree.tree(A).set_node_data("trait", {"a": (None, 2**65, -0.0)})
    original = tree.write(features=["trait"], include_metadata=True)
    run([], original, original)
    assert capsys.readouterr().out == "0\n"
    nexus = (
        "#NEXUS\nbegin trees;\ntranslate 1 a, 2 b, 3 c, 4 d;\n"
        "tree x = ((1:1,2:1):1,(3:1,4:1):1);\nend;"
    )
    run([], nexus, A)
    assert capsys.readouterr().out == "0\n"
    run([], A * 30, B)
    result = capsys.readouterr()
    assert result.out == "2\n"
    assert "first" in result.err.lower()


def test_atomic_same_path_and_failures(tmp_path, capsys, monkeypatch):
    """Read inputs before replacement and preserve destinations after failures."""
    path = tmp_path / "first.nwk"
    path.write_text(A)
    run(["-o", str(path)], str(path), B)
    assert path.read_text() == "2\n"
    path.write_text("original")
    monkeypatch.setattr(toytree.distance, "get_treedist_rf", lambda *a, **k: np.inf)
    with pytest.raises(ValueError, match="nonfinite"):
        run(["-o", str(path)])
    assert path.read_text() == "original"
    monkeypatch.setattr(toytree.distance, "get_treedist_rf", lambda *a, **k: 2)

    def fail(*args):
        raise OSError("cannot publish")

    monkeypatch.setattr(os, "replace", fail)
    with pytest.raises(OSError, match="publish"):
        run(["-o", str(path)])
    assert path.read_text() == "original"
    assert list(tmp_path.iterdir()) == [path]
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize(
    "args", [["--help"], ["--schema"], ["--list"], ["--list", "--json"]]
)
def test_lazy_discovery(args):
    """Help, schemas, and metric lists do not import plotting or scientific code."""
    code = f"""
import sys
from toytree.cli.subparsers import get_parser_distance
from toytree.cli.cli_distance import run_distance
try:
    args = get_parser_distance().parse_args({args!r})
    run_distance(args)
except SystemExit as exc:
    assert exc.code == 0
for name in ('numpy', 'scipy', 'pandas', 'toyplot'):
    assert name not in sys.modules, name
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    if "--schema" in args or "--json" in args:
        assert "branch-score" in str(json.loads(result.stdout))
    elif "--help" in args:
        assert "Examples\n--------" in result.stdout
        assert "-s, --similarity" in result.stdout


def test_help_examples(tmp_path):
    """Execute every help example with small, known inputs."""
    (tmp_path / "first.nwk").write_text(A)
    (tmp_path / "second.nwk").write_text(B)
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
    )
    examples = [
        s[2:]
        for s in get_parser_distance().format_help().splitlines()
        if s.startswith("$ ")
    ]
    for script in examples:
        result = subprocess.run(
            ["bash", "-o", "pipefail", "-c", script],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, (script, result.stderr)
    assert "symmetric_divergence\t2" in (tmp_path / "quartets.tsv").read_text()


def test_prefix_ambiguity():
    """Distance has an unambiguous prefix; bare d also matches draw."""
    from toytree.cli.main import _expand_subcommand_prefix, setup_parsers

    parser = setup_parsers()
    assert _expand_subcommand_prefix(parser, ["dis", "--list"])[0] == "distance"
    with pytest.raises(SystemExit):
        _expand_subcommand_prefix(parser, ["d"])


def test_url_input_uses_shared_parser(monkeypatch, capsys):
    """Read URL responses through public transport without a live network."""
    from types import SimpleNamespace

    import requests

    calls = []

    def fetch(url, timeout):
        calls.append((url, timeout))
        return SimpleNamespace(text=A, raise_for_status=lambda: None)

    monkeypatch.setattr(requests, "get", fetch)
    run([], "https://example.org/tree.nwk", B)
    assert capsys.readouterr().out == "2\n"
    assert calls == [("https://example.org/tree.nwk", 30)]


def test_json_serialization_failure_is_atomic(tmp_path, capsys, monkeypatch):
    """No output is published if result JSON cannot be serialized."""
    from toytree.cli import cli_distance

    path = tmp_path / "result.json"
    path.write_text("original")

    def fail(*args, **kwargs):
        raise ValueError("serialization failed")

    monkeypatch.setattr(cli_distance.json, "dumps", fail)
    with pytest.raises(ValueError, match="serialization failed"):
        run(["--json", "-o", str(path)])
    assert path.read_text() == "original"
    assert capsys.readouterr().out == ""


def test_discovery_file_publication_stays_lazy(tmp_path):
    """Saving a catalog uses the same atomic publisher without scientific imports."""
    path = tmp_path / "metrics.json"
    code = f"""
import sys
from toytree.cli.cli_distance import run_distance
from toytree.cli.subparsers import get_parser_distance
args = get_parser_distance().parse_args(['--list', '--json', '-o', {str(path)!r}])
run_distance(args)
assert not set(('numpy', 'pandas', 'scipy', 'toyplot')) & set(sys.modules)
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout == ""
    assert set(json.loads(path.read_text())["metrics"]) == set(METRICS)
