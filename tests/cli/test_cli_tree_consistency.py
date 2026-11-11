# ruff: noqa: D101,D102,D103
"""Cross-command preflight, discovery, and atomic publication guarantees."""

import io
import json
import shlex
import subprocess
import sys
from contextlib import redirect_stdout
from pathlib import Path

import pytest

import toytree
from toytree.cli.main import main

TREE = "((a:1,b:1)95:1,(c:1,d:1)80:1):0.5;"
COMMANDS = [
    ("collapse", ["--min-support", "90"]),
    ("prune", ["--nodes", "a", "c"]),
    ("relabel", ["--prepend", "species_"]),
    ("consensus", []),
    ("distance", ["-j", TREE]),
]


def invoke(command, *args):
    return main(shlex.join([command, *map(str, args)]))


class UnreadableInput:
    def isatty(self):
        raise AssertionError("must validate before inspecting stdin")

    def read(self, *args):
        raise AssertionError("must validate before reading stdin")

    @property
    def buffer(self):
        raise AssertionError("must validate before reading stdin")


@pytest.mark.parametrize("command,options", COMMANDS)
@pytest.mark.parametrize("destination", ["directory", "missing-parent", "empty"])
def test_destination_rejected_before_input(
    command, options, destination, tmp_path, monkeypatch, capsys
):
    monkeypatch.setattr(sys, "stdin", UnreadableInput())
    output = {
        "directory": tmp_path,
        "missing-parent": tmp_path / "missing" / "out",
        "empty": "",
    }[destination]
    assert invoke(command, *options, "-o", output) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "output" in captured.err
    assert "must validate" not in captured.err
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    "command,options",
    [
        ("collapse", ["-n"]),
        ("prune", ["-n"]),
        ("prune", ["--drop"]),
        ("prune", ["--clade"]),
        ("relabel", ["-p", "x", "-n"]),
    ],
)
@pytest.mark.parametrize("query", ["", "idx:", "idx:1.5", "~["])
def test_selector_syntax_before_input(command, options, query, monkeypatch, capsys):
    monkeypatch.setattr(sys, "stdin", UnreadableInput())
    assert invoke(command, *options, query) == 1
    captured = capsys.readouterr()
    assert not captured.out
    assert "selector" in captured.err
    assert "must validate" not in captured.err


@pytest.mark.parametrize("flag", ["--features", "--edge-features"])
@pytest.mark.parametrize("feature", ["", "   "])
def test_consensus_empty_feature_before_input(flag, feature, monkeypatch, capsys):
    monkeypatch.setattr(sys, "stdin", UnreadableInput())
    assert invoke("consensus", flag, feature) == 1
    captured = capsys.readouterr()
    assert not captured.out
    assert "feature names must be nonempty" in captured.err


@pytest.mark.parametrize(
    "text,expected",
    [
        ("a\tx\na\ty\n", "duplicate"),
        ("a\n", "column"),
        ("~[\tx\n", "regex"),
        ("idx:no\tx\n", "index"),
    ],
)
def test_mapping_errors_before_tree_input(
    text, expected, tmp_path, monkeypatch, capsys
):
    path = tmp_path / "names.tsv"
    path.write_text(text)
    monkeypatch.setattr(sys, "stdin", UnreadableInput())
    assert invoke("relabel", "--imap", path) == 1
    captured = capsys.readouterr()
    assert not captured.out
    assert expected in captured.err.lower()
    assert "must validate" not in captured.err


def test_mapping_file_read_once_preserves_selected_replacement_rules(
    tmp_path, monkeypatch, capsys
):
    path = tmp_path / "names.tsv"
    # Unselected empty replacements are allowed; whitespace is a valid name.
    path.write_text('a\t" "\nb\t\n')
    original = Path.open
    reads = []

    def opened(self, *args, **kwargs):
        if self == path:
            reads.append(self)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Path, "open", opened)
    assert invoke("relabel", "-i", TREE, "-m", path, "-n", "a") == 0
    assert reads == [path]
    assert toytree.tree(capsys.readouterr().out).get_tip_labels() == [
        " ",
        "b",
        "c",
        "d",
    ]


@pytest.mark.parametrize("command,options", COMMANDS)
@pytest.mark.parametrize("failure", [None, "serialization", "replacement"])
def test_same_path_modes_and_cleanup(
    command, options, failure, tmp_path, monkeypatch, capsys
):
    from toytree.cli import _node_data, _publication, cli_distance

    path = tmp_path / "tree.nwk"
    path.write_text(TREE)
    path.chmod(0o640)

    def fail(*args, **kwargs):
        raise ValueError("injected failure")

    if failure == "serialization":
        if command == "distance":
            options = [*options, "--json"]
            monkeypatch.setattr(cli_distance.json, "dumps", fail)
        else:
            monkeypatch.setattr(_node_data, "portable_newick", fail)
    elif failure == "replacement":
        monkeypatch.setattr(_publication.os, "replace", fail)
    assert invoke(command, "-i", path, *options, "-o", path) == (1 if failure else 0)
    captured = capsys.readouterr()
    assert not captured.out
    assert path.stat().st_mode & 0o777 == 0o640
    assert list(tmp_path.iterdir()) == [path]
    if failure:
        assert path.read_text() == TREE
        assert "injected failure" in captured.err
    elif command == "distance":
        assert path.read_text() == "0\n"
    else:
        result = toytree.tree(path)
        assert result.ntips == (2 if command == "prune" else 4)


@pytest.mark.parametrize("output", [None, "-"])
def test_distance_discovery_uses_shared_publisher(output, monkeypatch):
    from toytree.cli import _publication

    calls = []
    monkeypatch.setattr(
        _publication, "publish", lambda payload, path: calls.append((payload, path))
    )
    options = [] if output is None else ["-o", output]
    assert invoke("distance", "--list", "--json", *options) == 0
    assert len(calls) == 1
    assert calls[0][1] == output
    assert "branch-score" in json.loads(calls[0][0])["metrics"]


@pytest.mark.parametrize("command,options", COMMANDS)
def test_schema_contract_and_lazy_discovery(command, options):
    code = f"""
import contextlib, io, json, sys
from toytree.cli.main import main
out = io.StringIO()
with contextlib.redirect_stdout(out):
    try: main({command!r} + ' --schema')
    except SystemExit as exc: assert exc.code == 0
record = json.loads(out.getvalue())
assert record['schema_version'] == 1
assert record['contract']['publication']['same_path']
assert not any(i.split('.')[0] in ('numpy', 'pandas', 'toyplot') for i in sys.modules)
print(out.getvalue())
"""
    result = subprocess.run(
        [sys.executable, "-c", code], text=True, capture_output=True
    )
    assert result.returncode == 0, result.stderr
    record = json.loads(result.stdout)
    assert "contract" in record


def test_collapse_self_contained_help_example(capsys):
    assert (
        invoke(
            "collapse",
            "-i",
            "((a,b)clade_A,c);",
            "-I",
            "name",
            "-n",
            "name:clade_A",
            "--stats",
        )
        == 0
    )
    captured = capsys.readouterr()
    assert toytree.tree(captured.out).nnodes == 4
    assert "Collapsed 1" in captured.err


def test_every_collapse_help_example(tmp_path, monkeypatch):
    from toytree.cli._collapse_cli import get_parser

    monkeypatch.chdir(tmp_path)
    (tmp_path / "TREE.nwk").write_text(TREE)
    examples = [
        line[2:]
        for line in get_parser().format_help().splitlines()
        if line.startswith("$ ")
    ]
    assert len(examples) == 4
    for example in examples:
        payload = ""
        for stage in example.split(" | "):
            tokens = shlex.split(stage)
            assert tokens[0] == "toytree"
            with io.TextIOWrapper(io.BytesIO(payload.encode())) as source:
                out = io.StringIO()
                with monkeypatch.context() as patch, redirect_stdout(out):
                    patch.setattr(sys, "stdin", source)
                    assert main(shlex.join(tokens[1:])) == 0
                payload = out.getvalue()
    assert "<svg" in (tmp_path / "collapsed.svg").read_text()
    assert toytree.tree(tmp_path / "collapsed.nwk").ntips == 4
    assert "TOYTREE" not in (tmp_path / "plain.nwk").read_text()


def test_consensus_repeated_features_preserve_ownership_and_summaries(capsys):
    from toytree.cli._node_data import portable_newick

    tree = toytree.tree(TREE).set_node_data(
        "rate", default=1.5, metadata={"association": "edge"}
    )
    text = portable_newick(tree)
    assert invoke("consensus", "-i", text, "-f", "rate") == 0
    expected = capsys.readouterr().out
    assert invoke("consensus", "-i", text, "-f", "rate", "rate") == 0
    actual = capsys.readouterr().out
    assert actual == expected
    result = toytree.tree(actual)
    assert result.feature_metadata["rate_mean"]["association"] == "edge"
