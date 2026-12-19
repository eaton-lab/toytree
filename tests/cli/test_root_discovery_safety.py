"""Root CLI validation order, selectors, discovery, and publication."""

import io
import json
import subprocess
import sys
from contextlib import redirect_stdout

import pytest

import toytree
from toytree.cli._root_cli import METHODS, get_parser_root
from toytree.cli.cli_root import run_root
from toytree.utils import ToytreeError


def run(*args):
    """Run."""
    parsed = get_parser_root().parse_args(args)
    out = io.StringIO()
    with redirect_stdout(out):
        run_root(parsed)
    return out.getvalue()


@pytest.mark.parametrize(
    "method,extra",
    [
        ("outgroup", ["-n", "a", "--root-dist", "nan"]),
        ("mad", ["--min-dist", "0"]),
        ("mad", ["--prefix", "run"]),
        ("mad", ["--overwrite-features"]),
        ("mad", ["-n", "~["]),
        ("dlc", ["--species-tree", "missing", "--delim", "["]),
        ("dlc", ["--species-tree", "missing", "--weight-losses", "-1"]),
        ("dlc", ["--species-tree", "missing", "--imap", "-", "--imap-sep", ""]),
    ],
)
def test_invalid_options_never_read_input(method, extra, monkeypatch):
    """Invalid options never read input."""
    import toytree.cli._tree_transport as transport

    def fail(*args, **kwargs):
        pytest.fail("input read before validation")

    monkeypatch.setattr(transport, "read_tree_auto", fail)
    with pytest.raises((ToytreeError, ValueError, __import__("re").error)):
        run(method, "-i", "missing", *extra)


@pytest.mark.parametrize("selector", ["0", "idx:0", "name:001", "~^001$"])
def test_selectors(selector):
    """Selectors."""
    text = "((001:1,b:2):3,c:4,d:5);"
    expected = toytree.tree(text).root(0)
    result = toytree.tree(run("outgroup", "-i", text, "-n", selector))
    assert result.write() == expected.write()


def test_overlap_and_root_rejection():
    """Overlap and root rejection."""
    text = "((a:1,b:2):3,c:4,d:5);"
    assert run("outgroup", "-i", text, "-n", "a", "idx:0") == run(
        "outgroup", "-i", text, "-n", "a"
    )
    for selection in ["idx:-1", "unknown"]:
        with pytest.raises(ToytreeError):
            run("outgroup", "-i", text, "-n", selection)


@pytest.mark.parametrize("method", METHODS)
def test_schema_is_lazy_and_skips_required_arguments(method):
    """Schema is lazy and skips required arguments."""
    code = f"""import sys
from toytree.cli._root_cli import get_parser_root
try:
    get_parser_root().parse_args([{method!r}, '--schema'])
except SystemExit as exc:
    assert exc.code == 0
assert 'toytree.mod._src.root_funcs' not in sys.modules
assert 'numpy' not in sys.modules
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    record = json.loads(result.stdout)
    assert record["data_format"]["method"] == method
    assert record["data_format"]["output"] == "metadata-preserving Newick"


def test_list_and_invalid_discovery_combinations():
    """List and invalid discovery combinations."""
    from toytree.cli._root_cli import show_help

    out = io.StringIO()
    with redirect_stdout(out):
        show_help(get_parser_root().parse_args(["--list", "--json"]))
    assert {r["method"] for r in json.loads(out.getvalue())["methods"]} == set(METHODS)
    with pytest.raises(ValueError, match="requires --list"):
        show_help(get_parser_root().parse_args(["--json"]))
    with pytest.raises(ToytreeError, match="overview"):
        run("--list", "midpoint", "-i", "missing")


def test_mad_existing_data_and_same_path_output(tmp_path):
    """Mad existing data and same path output."""
    tree = toytree.tree("((a:1,b:2):3,c:4,d:5);").set_node_data("MAD", {0: "keep"})
    path = tmp_path / "tree.nwk"
    tree.write(path, features=["MAD"], include_metadata=True)
    assert run("mad", "-i", str(path), "-o", str(path)) == ""
    assert toytree.tree(path).get_nodes("a")[0].MAD == "keep"
    before = path.read_bytes()
    with pytest.raises(ToytreeError, match="collisions"):
        run("mad", "-i", str(path), "-o", str(path), "--store-scores")
    assert path.read_bytes() == before


def test_serialization_failure_leaves_destination_and_stdout_unchanged(
    tmp_path, monkeypatch
):
    """Serialization failure leaves destination and stdout unchanged."""
    destination = tmp_path / "out.nwk"
    destination.write_text("keep")

    def fail(*args, **kwargs):
        raise ToytreeError("injected serialization failure")

    import toytree.io.src.trees.writer as writer

    monkeypatch.setattr(writer, "write", fail)
    out = io.StringIO()
    with redirect_stdout(out), pytest.raises(ToytreeError):
        run("midpoint", "-i", "((a:1,b:2):3,c:4,d:5);", "-o", str(destination))
    assert out.getvalue() == ""
    assert destination.read_text() == "keep"


@pytest.mark.parametrize(
    "command",
    [
        command
        for examples in __import__(
            "toytree.cli._root_cli", fromlist=["EXAMPLES"]
        ).EXAMPLES.values()
        for command in examples
    ],
)
def test_all_help_examples_execute(command, tmp_path):
    """Run the exact help commands with compatible documented input files."""
    import os
    from pathlib import Path

    (tmp_path / "TREE.nwk").write_text("((A:1,B:2)prefix:3,C:4,D:5);")
    (tmp_path / "GENE.nwk").write_text("((A:1,B:2):3,C:4,D:5);")
    (tmp_path / "SPECIES.nwk").write_text("((A,B),(C,D));")
    (tmp_path / "IMAP.tsv").write_text("A\tA\nB\tB\nC\tC\nD\tD\n")
    env = dict(os.environ)
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[2])
    result = subprocess.run(
        ["bash", "-o", "pipefail", "-c", command],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
