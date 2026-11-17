# ruff: noqa: D103
"""Relabel selection, errors, atomic publication, and executable discovery."""

import io
import json
import os
import shlex
import subprocess
import sys

import pytest

import toytree
from toytree.cli.main import main

TREE = "((001:1,a:2)AB:3,a:4)R:5;"


def invoke(*args):
    return main(shlex.join(["relabel", *map(str, args)]))


@pytest.mark.parametrize(
    "query,indices",
    [
        ("0", [0]),
        ("idx:1", [1]),
        ("name:001", [0]),
        ("a", [1, 2]),
        ("~^a", [1, 2]),
    ],
)
def test_shared_selectors(query, indices, capsys):
    assert invoke("-i", TREE, "-I", "name", "-n", query, "-p", "X_") == 0
    result = toytree.tree(capsys.readouterr().out)
    original = toytree.tree(TREE, internal_labels="name")
    assert [n.name for n in result] == [
        ("X_" if n.idx in indices else "") + n.name for n in original
    ]


def test_internal_root_and_overlapping_selections(capsys):
    assert (
        invoke(
            "-i",
            TREE,
            "-I",
            "name",
            "--all-nodes",
            "-n",
            "AB",
            "idx:3",
            "R",
            "-a",
            "_X",
            "--stats",
        )
        == 0
    )
    captured = capsys.readouterr()
    result = toytree.tree(captured.out)
    assert result[3].name == "AB_X" and result[4].name == "R_X"
    assert "Selected nodes: 2; changed names: 2." in captured.err


@pytest.mark.parametrize(
    "args",
    [
        [],
        ["--delim-idxs", "0"],
        ["--delim-join", "_", "-p", "x"],
        ["-d", ""],
        ["--allow-unmatched", "-p", "x"],
    ],
)
def test_invalid_options_before_input(args, monkeypatch, capsys):
    class NoRead:
        def isatty(self):
            raise AssertionError("must not read input")

    monkeypatch.setattr(sys, "stdin", NoRead())
    assert invoke(*args) == 1
    assert not capsys.readouterr().out


@pytest.mark.parametrize("args", [["-n"], ["--tips-only", "--all-nodes", "-p", "x"]])
def test_parser_errors(args):
    with pytest.raises(SystemExit) as exc:
        invoke(*args)
    assert exc.value.code == 2


@pytest.mark.parametrize(
    "args",
    [
        ["-n", "missing", "-p", "x"],
        ["-n", "AB", "-p", "x"],
        ["-n", "~[", "-p", "x"],
        ["-d", "|", "--delim-idxs", "3"],
        ["--strip", "01a"],
        ["-p", "X_", "--require-unique"],
    ],
)
def test_invalid_edits_preserve_destination(args, tmp_path, capsys):
    path = tmp_path / "existing.nwk"
    path.write_text("untouched")
    assert invoke("-i", TREE, "-I", "name", *args, "-o", path) == 1
    assert not capsys.readouterr().out
    assert path.read_text() == "untouched"


def test_mapping_selection_and_unmatched_policy(tmp_path, capsys):
    path = tmp_path / "map.tsv"
    path.write_text("idx:0\tfirst\nidx:1\tsecond\nmissing\tthird\n")
    assert invoke("-i", TREE, "-m", path) == 1
    assert not capsys.readouterr().out
    assert (
        invoke("-i", TREE, "-n", "idx:0", "-p", "X_", "-m", path, "--allow-unmatched")
        == 0
    )
    captured = capsys.readouterr()
    assert "WARNING" in captured.err
    assert toytree.tree(captured.out).get_tip_labels() == ["first", "a", "a"]


def test_same_path_and_stdin_stdout(tmp_path, capsys, monkeypatch):
    path = tmp_path / "tree.nwk"
    path.write_text(TREE)
    assert invoke("-i", path, "-I", "name", "-p", "X_", "-o", path) == 0
    assert not capsys.readouterr().out
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(path.read_bytes())))
    assert invoke("-i", "-", "-a", "_Y", "-o", "-") == 0
    assert toytree.tree(capsys.readouterr().out).get_tip_labels() == [
        "X_001_Y",
        "X_a_Y",
        "X_a_Y",
    ]


@pytest.mark.parametrize("failure", ["serialization", "publication"])
def test_failure_does_not_modify_destination(failure, tmp_path, monkeypatch, capsys):
    from toytree.cli import _node_data

    path = tmp_path / "tree.nwk"
    path.write_text(TREE)

    def fail(*args, **kwargs):
        raise ValueError("injected failure")

    if failure == "serialization":
        monkeypatch.setattr(_node_data, "portable_newick", fail)
    else:
        monkeypatch.setattr("os.replace", fail)
    assert invoke("-i", path, "-p", "X_", "-o", path) == 1
    assert not capsys.readouterr().out
    assert path.read_text() == TREE
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize("option", ["--help", "--schema"])
def test_discovery_is_lightweight(option):
    code = f"""import sys
from toytree.cli.main import main
try: main("relabel {option}")
except SystemExit as exc: assert exc.code == 0
assert not any(k.split('.')[0] in ('numpy', 'pandas', 'toyplot') for k in sys.modules)
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    if option == "--schema":
        assert "--require-unique" in result.stdout
        json.loads(result.stdout)
    else:
        assert "Text transformations:" in result.stdout
        assert "-m, --imap path" in result.stdout
        assert "cli-trees/#rename-node-labels" in result.stdout


def test_nexus_input_and_prefix(capsys):
    tree = toytree.tree("(a:1,b:2);")
    nexus = tree.write(nexus=True, include_metadata=True)
    assert main(shlex.join(["rela", "-i", nexus, "-p", "X_"])) == 0
    assert toytree.tree(capsys.readouterr().out).get_tip_labels() == ["X_a", "X_b"]
    with pytest.raises(SystemExit):
        main("re --help")


def test_every_help_example_executes(tmp_path):
    from pathlib import Path

    from toytree.cli.subparsers import get_parser_relabel

    tree = toytree.tree("(sample_a|batch|1:1,sample_b|batch|2:2);")
    (tmp_path / "tree.nwk").write_text(tree.write())
    (tmp_path / "names.tsv").write_text("sample_a|batch|1\tSpecies A\n")
    examples = [
        line[2:]
        for line in get_parser_relabel().format_help().splitlines()
        if line.startswith("$ ")
    ]
    # Execute the current checkout even when this test environment has no
    # installed console script. Installed entrypoints have separate wheel tests.
    executable = shlex.join([sys.executable, "-m", "toytree.cli.main"])
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(
        filter(None, [str(Path(__file__).resolve().parents[2]), env.get("PYTHONPATH")])
    )
    for example in examples:
        result = subprocess.run(
            [
                "bash",
                "-o",
                "pipefail",
                "-c",
                example.replace("toytree ", executable + " "),
            ],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            env=env,
        )
        assert result.returncode == 0, (example, result.stderr)
        if result.stdout:
            assert toytree.tree(result.stdout).ntips == 2
    assert (
        toytree.tree(str(tmp_path / "renamed.nwk"))
        .get_tip_labels()[0]
        .startswith("species_")
    )
    assert (
        toytree.tree(str(tmp_path / "renamed-plain.nwk")).get_tip_labels()[0]
        == "Species A"
    )
    assert "<svg" in (tmp_path / "labels.svg").read_text()
