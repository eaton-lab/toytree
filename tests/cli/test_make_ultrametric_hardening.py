"""Validation, portable output, discovery, and report publication contracts."""

import io
import json
import os
import subprocess
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.cli.cli_make_ultrametric import _parse_calibrations, run_make_ultrametric
from toytree.cli.subparsers import get_parser_make_ultrametric
from toytree.core.apis import TreeModAPI
from toytree.utils import ToytreeError

TREE = "((a:1,b:2)AB:1,c:3)ROOT:7;"


def run(*args):
    """Use the public command parser and runtime, capturing only tree stdout."""
    parsed = get_parser_make_ultrametric().parse_args(list(args))
    out = io.StringIO()
    with redirect_stdout(out):
        run_make_ultrametric(parsed)
    return out.getvalue()


@pytest.mark.parametrize(
    "flags",
    [
        ["--json"],
        ["--nstarts", "1"],
        ["--seed", "0"],
        ["--report", "x.json"],
        ["-m", "clock", "--max-refine", "0"],
        ["-m", "clock", "-k", "2"],
        ["-m", "clock", "-l", "1"],
        ["-m", "discrete"],
        ["-m", "clock", "--nstarts", "0"],
        ["-m", "clock", "-j", "0"],
        ["-m", "clock", "--max-iter", "0"],
        ["-m", "clock", "--max-fun", "-1"],
        ["-m", "clock", "--seed", "-1"],
        ["-m", "discrete", "-k", "0"],
        ["-m", "relaxed", "-l", "nan"],
        ["-m", "correlated", "-l", "inf"],
        ["-m", "correlated", "-l", "1", "--max-refine", "-1"],
    ],
)
def test_invalid_controls_precede_input(monkeypatch, flags):
    """An invalid invocation never reads stdin or a file."""
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **k: pytest.fail("input read"),
    )
    with pytest.raises(ValueError):
        run(*flags)


@pytest.mark.parametrize(
    "items",
    [
        ["AB=1", "idx:3=1"],
        ["AB=1", "AB=2"],
        ["~.=1"],
        ["missing=1"],
        ["idx:99=1"],
        ["a=0"],
        ["AB=nan"],
        ["AB=inf"],
        ["AB=-1"],
        ["AB=2-1"],
        ["ROOT=1", "AB=2"],
        ["=1"],
        ["AB="],
        ["AB"],
    ],
)
def test_calibration_errors(items):
    """Calibration errors."""
    with pytest.raises((ValueError, ToytreeError)):
        _parse_calibrations(toytree.tree(TREE), items)


def test_selectors_and_intervals():
    """Selectors and intervals."""
    tree = toytree.tree(TREE).set_node_data("name", {3: "123"})
    assert _parse_calibrations(tree, ["name:123=1e-1-2e-1", "idx:-1=1."]) == {
        3: (0.1, 0.2),
        4: (1.0, 1.0),
    }
    assert _parse_calibrations(tree, ["~^123$=0.2"])[3] == (0.2, 0.2)
    with pytest.raises((ValueError, ToytreeError)):
        _parse_calibrations(tree, ["123=1"])
    duplicate = toytree.tree("(((a,b)X,c)X,d);")
    with pytest.raises(ValueError, match="exactly one"):
        _parse_calibrations(duplicate, ["X=1"])
    with pytest.raises(SystemExit):
        get_parser_make_ultrametric().parse_args(["-c"])


@pytest.mark.parametrize(
    "method,options,kwargs",
    [
        ("extend", [], {}),
        ("clock", [], {}),
        ("discrete", ["-k", "2"], {"ncategories": 2}),
        ("relaxed", ["-l", "0.5"], {"lam": 0.5}),
        ("uncorrelated_lognormal", ["-l", "0.5"], {"lam": 0.5}),
        ("correlated", ["-l", "0.5"], {"lam": 0.5}),
    ],
)
def test_cli_and_public_apis_agree(tmp_path, method, options, kwargs):
    """Cli and public apis agree."""
    tree = toytree.tree(TREE)
    tree = tree.set_node_data("trait", {0: [1, None, "x"], 3: (True, 2**60)})
    source = tmp_path / "tree.nwk"
    source.write_text(tree.write(features=["trait"], include_metadata=True))
    report = tmp_path / "report.json"
    if method == "extend":
        expected = tree.mod.edges_extend_tips_to_align()
        flags = []
    else:
        flags = ["--seed", "4", "-r", str(report)]
        fit = tree.mod.edges_make_ultrametric(method, seed=4, full=True, **kwargs)
        assert fit["fit_usable"]
        expected = fit["tree"]
        direct = getattr(toytree.mod, f"edges_make_ultrametric_{method}")(
            tree, seed=4, full=True, **kwargs
        )
        np.testing.assert_allclose(
            direct["tree"].get_node_data("dist"), expected.get_node_data("dist")
        )
    observed = toytree.tree(
        run("-i", str(source), "-m", method, *options, *flags, "-o", "-")
    )
    np.testing.assert_allclose(
        observed.get_node_data("dist"), expected.get_node_data("dist")
    )
    assert observed.treenode.dist == 7
    assert observed[0].trait == [1, None, "x"]
    assert observed[3].trait == (True, 2**60)
    if method != "extend":
        record = json.loads(report.read_text(), parse_constant=lambda x: pytest.fail(x))
        assert record["kind"] == "toytree-ultrametric-report"
        assert record["schema_version"] == 1
        assert record["fit_usable"]
        assert "tree" not in record["diagnostics"]
        assert record["diagnostics"]["pseudologlik"] == fit["pseudologlik"]
        assert record["settings"]["nstarts"] == {
            "discrete": 8,
            "correlated": 4,
            "uncorrelated_lognormal": 4,
        }.get(method, 1)


def test_stdin_nexus_collection_and_stats(tmp_path, monkeypatch, capsys):
    """Stdin nexus collection and stats."""
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(TREE.encode())))
    result = toytree.tree(run("--stats"))
    assert result.is_ultrametric()
    assert "extended 1/3 tips" in capsys.readouterr().err
    path = tmp_path / "trees.nex"
    path.write_text(toytree.mtree([TREE, TREE]).write(nexus=True))
    assert toytree.tree(run("-i", str(path))).is_ultrametric()
    assert "first" in capsys.readouterr().err.lower()


def test_safe_same_path_and_portable_metadata(tmp_path):
    """Safe same path and portable metadata."""
    path = tmp_path / "tree.nwk"
    tree = toytree.tree(TREE).set_node_data(
        "state",
        {0: "z", 3: "a"},
        metadata={"type": "categorical", "state_labels": ["z", "a"]},
    )
    path.write_text(tree.write(features=["state"], include_metadata=True))
    assert run("-i", str(path), "-o", str(path)) == ""
    out = toytree.tree(path)
    assert out.is_ultrametric()
    assert out.feature_metadata == tree.feature_metadata
    assert out[3].state == "a"
    assert out.treenode.dist == 7


@pytest.mark.parametrize(
    "case", ["input", "output", "directory", "missing-parent", "stdout", "hardlink"]
)
def test_report_destinations_checked_before_fit(tmp_path, monkeypatch, case):
    """Report destinations checked before fit."""
    source = tmp_path / "input.nwk"
    source.write_text(TREE)
    dest = tmp_path / "out.nwk"
    dest.write_text("old tree")
    reports = {
        "input": source,
        "output": dest,
        "directory": tmp_path,
        "missing-parent": tmp_path / "missing" / "report.json",
        "stdout": "-",
    }
    if case == "hardlink":
        alias = tmp_path / "alias.json"
        os.link(source, alias)
        reports[case] = alias
    monkeypatch.setattr(
        TreeModAPI, "edges_make_ultrametric", lambda *a, **k: pytest.fail("fit called")
    )
    with pytest.raises(ValueError):
        run("-i", str(source), "-o", str(dest), "-m", "clock", "-r", str(reports[case]))
    assert source.read_text() == TREE
    assert dest.read_text() == "old tree"


def fake_fit(usable=True, **extras):
    """Fake fit."""
    return dict(
        tree=toytree.tree("(a:1,b:1);"),
        fit_usable=usable,
        converged=usable,
        failure_reasons=[] if usable else ["optimizer_not_converged"],
        optimizer_message="test",
        **extras,
    )


def test_failed_fit_report_is_strict_and_tree_unchanged(tmp_path, monkeypatch):
    """Failed fit report is strict and tree unchanged."""
    report = tmp_path / "fit.json"
    dest = tmp_path / "tree.nwk"
    dest.write_text("original")
    monkeypatch.setattr(
        TreeModAPI,
        "edges_make_ultrametric",
        lambda *a, **k: fake_fit(
            False, rates=np.array([np.nan, np.inf, 1.0]), nested={"n": np.int64(2)}
        ),
    )
    with pytest.raises(ToytreeError, match="unusable"):
        run("-i", TREE, "-m", "clock", "-r", str(report), "-o", str(dest))
    record = json.loads(report.read_text(), parse_constant=lambda x: pytest.fail(x))
    assert record["diagnostics"]["rates"] == [None, None, 1.0]
    assert record["diagnostics"]["nested"] == {"n": 2}
    assert dest.read_text() == "original"


@pytest.mark.parametrize(
    "kind", ["report-serialization", "tree-serialization", "stage", "replace"]
)
def test_failure_does_not_publish_tree_or_partial_report(tmp_path, monkeypatch, kind):
    """Failure does not publish tree or partial report."""
    report = tmp_path / "fit.json"
    report.write_text("old report")
    dest = tmp_path / "tree.nwk"
    dest.write_text("old tree")
    monkeypatch.setattr(
        TreeModAPI,
        "edges_make_ultrametric",
        lambda *a, **k: fake_fit(
            extra=object() if kind == "report-serialization" else 1
        ),
    )
    if kind == "tree-serialization":
        monkeypatch.setattr(
            "toytree.cli._node_data.portable_newick",
            lambda *a: (_ for _ in ()).throw(ValueError("serialize")),
        )
    if kind == "replace":
        monkeypatch.setattr(
            "toytree.cli._publication.os.replace",
            lambda *a: (_ for _ in ()).throw(OSError("replace")),
        )
    if kind == "stage":
        from toytree.cli import _publication

        original = _publication.tempfile.NamedTemporaryFile
        calls = []

        def broken(*a, **k):
            calls.append(1)
            if (
                len(calls) == 4
            ):  # both preflights, report staged, then tree staging fails
                raise OSError("stage")
            return original(*a, **k)

        monkeypatch.setattr(_publication.tempfile, "NamedTemporaryFile", broken)
    with pytest.raises((TypeError, ValueError, OSError)):
        run("-i", TREE, "-m", "clock", "-r", str(report), "-o", str(dest))
    assert dest.read_text() == "old tree"
    assert report.read_text() == "old report"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["fit.json", "tree.nwk"]


@pytest.mark.parametrize(
    "args", [["--schema"], ["--list"], ["--list", "--json"], ["-h"]]
)
def test_discovery_without_science_imports(args):
    """Discovery without science imports."""
    script = """
import sys
from toytree.cli.main import main
try:
    main()
except SystemExit as exc:
    assert exc.code == 0
assert not any(k in sys.modules for k in ('numpy','scipy','pandas','toyplot'))
"""
    proc = subprocess.run(
        [sys.executable, "-c", script, "make-ultrametric", *args],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    if "--schema" in args or "--json" in args:
        json.loads(proc.stdout)
    else:
        assert "extend" in proc.stdout


def test_every_help_example(tmp_path):
    """Execute complete examples, including rooting/drawing/export pipelines."""
    (tmp_path / "TREE.nwk").write_text("((a:1,b:1):1,(c:1,d:1):1);")
    help_text = get_parser_make_ultrametric().format_help()
    env = dict(
        os.environ,
        PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
    )
    for line in help_text.splitlines():
        if line.startswith("$ "):
            proc = subprocess.run(
                ["bash", "-o", "pipefail", "-c", line[2:]],
                cwd=tmp_path,
                env=env,
                capture_output=True,
                text=True,
            )
            assert proc.returncode == 0, (line, proc.stderr)
    assert (tmp_path / "dated.svg").read_text().lstrip().startswith("<svg")


@pytest.mark.parametrize("method", ["extend", "clock"])
def test_scientific_metadata_sparse_values_and_repeated_cycles(tmp_path, method):
    """Changing lengths preserves edge ownership, ordered states, and sparse data."""
    tree = toytree.tree(TREE)
    tree = tree.set_node_data(
        "posterior",
        {0: [0.25, 0.75], 3: [0.8, 0.2]},
        metadata={
            "association": "edge",
            "type": "probabilities",
            "state_labels": [2, 1],
            "notes": {"source": "test"},
        },
    )
    tree[1].sparse = ("", 2**60, -0.0)
    tree[3].support = 95.0
    tree[-1].root_only = {"values": [True, None, "007"]}
    from toytree.cli._node_data import portable_newick

    path = tmp_path / "tree.nwk"
    path.write_text(portable_newick(tree))
    output = toytree.tree(run("-i", str(path), "-m", method))
    for _ in range(2):
        output = toytree.tree(portable_newick(output))
        assert output.feature_metadata == tree.feature_metadata
        assert output[0].posterior == [0.25, 0.75]
        assert output[3].posterior == [0.8, 0.2]
        assert output[1].sparse == ("", 2**60, -0.0)
        assert np.signbit(output[1].sparse[2])
        assert not hasattr(output[0], "sparse")
        assert output[3].support == 95.0
        assert output[-1].root_only == {"values": [True, None, "007"]}


def test_report_calibrations_and_hidden_migration_option(tmp_path):
    """Reports resolve default/fixed calibrations; schemas omit removed controls."""
    report = tmp_path / "fit.json"
    run("-i", TREE, "-m", "clock", "-r", str(report))
    assert json.loads(report.read_text())["calibrations"] == {"4": [1.0, 1.0]}
    run("-i", TREE, "-m", "clock", "-c", "name:ROOT=5", "-r", str(report))
    assert json.loads(report.read_text())["calibrations"] == {"4": [5.0, 5.0]}
    stream = io.StringIO()
    with redirect_stdout(stream), pytest.raises(SystemExit):
        get_parser_make_ultrametric().parse_args(["--schema"])
    schema = json.loads(stream.getvalue())
    flags = [flag for item in schema["options"] for flag in item["flags"]]
    assert "--full" not in flags
    assert "--report" in flags
    assert set(schema["data_format"]["methods"]) == {
        "extend",
        "clock",
        "discrete",
        "relaxed",
        "correlated",
        "uncorrelated_lognormal",
    }


def test_command_prefixes_and_removed_reporting_errors():
    """Prefix dispatch and removed modes retain clean, actionable command errors."""
    from contextlib import redirect_stderr

    from toytree.cli.main import main

    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        assert main("make-u --list --json") == 0
    assert "methods" in json.loads(out.getvalue())
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        assert main("make-ultrametric --json") != 0
    assert out.getvalue() == ""
    assert "--report" in err.getvalue()


@pytest.mark.parametrize(
    "method,flags,detail",
    [
        ("clock", [], "rate="),
        ("discrete", ["-k", "1"], "categories=1"),
        ("correlated", ["-l", "0.5"], "lambda=0.5"),
    ],
)
def test_model_specific_statistics(method, flags, detail, capsys):
    """Summaries identify model parameters without contaminating the tree stream."""
    output = run("-i", "(a:1,b:2);", "-m", method, *flags, "--stats")
    assert toytree.tree(output).is_ultrametric()
    summary = capsys.readouterr().err
    assert detail in summary
    assert "usable=True" in summary
    assert "root age=1" in summary
