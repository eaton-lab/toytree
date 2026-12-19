"""Preview routing, atomic publication, discovery, and real CLI pipelines."""

import io
import json
import os
import shlex
import subprocess
import sys
from contextlib import redirect_stderr, redirect_stdout

import pytest
from conftest import metadata_bytes

import toytree
from toytree.cli import cli_view
from toytree.cli._node_data import portable_newick
from toytree.cli.main import main
from toytree.cli.subparsers import get_parser_view
from toytree.data._src.interchange import export_record
from toytree.utils.src.ascii_unicode import get_ascii_or_unicode


def snapshot(tree):
    """Capture typed raw values and identities without DataFrame coercion."""
    record = export_record(tree, list(tree), sorted(tree.features))
    # Scientific metadata field order is not semantic; ordered state labels
    # and typed feature-container ordering remain part of the comparison.
    record["metadata"] = tree.feature_metadata
    return record


def run(*args):
    """Run through the public command dispatcher with isolated streams."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        status = main(shlex.join(["view", *map(str, args)]))
    return status, out.getvalue(), err.getvalue()


@pytest.fixture
def source(tmp_path):
    """Portable tree containing sparse, typed, edge-owned, and root data."""
    tree = toytree.tree("((a:0.1,a:0.2)95:0.3,2:0.4):0.5;")
    tree[0].X, tree[1].X = (2**60 + 1, -0.0, None), "nan"
    tree.treenode.X = {"root": ["001", True]}
    tree = tree.set_node_data(
        "group",
        {0: "B", 1: "A", 2: "B"},
        metadata={
            "association": "edge",
            "type": "categorical",
            "state_labels": ["B", "A"],
            "notes": {"source": "survey"},
        },
    )
    path = tmp_path / "tree.nwk"
    path.write_text(portable_newick(tree))
    return tree, path


@pytest.mark.parametrize("file_output", [False, True])
def test_passthrough_semantic_identity(source, tmp_path, file_output):
    """Display changes preserve topology, raw data, ownership, and state order."""
    tree, path = source
    preview = tmp_path / "preview.txt"
    flags = ["-o", str(preview)] if file_output else []
    status, out, err = run(
        "-i",
        path,
        "--pass-through",
        "--ladderize",
        "--features",
        "idx",
        "group",
        "--highlight-nodes",
        "name:a",
        *flags,
    )
    assert status == 0, err
    restored = toytree.tree(out)
    assert snapshot(restored) == snapshot(tree)
    assert portable_newick(restored) == portable_newick(tree)
    text = preview.read_text() if file_output else err
    assert "group" in text and "━" in text
    if file_output:
        assert err == ""
    assert "group" not in out.split(";")[-1]


@pytest.mark.parametrize(
    "flags",
    [
        ["--pass-through", "-o", "-"],
        ["--feature-format", "idx"],
        ["--feature-format", "idx={}", "--feature-format", "idx={:02d}"],
    ],
)
def test_conflicting_flags_no_output(source, flags):
    """Invalid routing and duplicate formats do not publish previews or trees."""
    _, path = source
    status, out, err = run("-i", path, *flags)
    assert status == 1 and not out and "Error:" in err


@pytest.mark.parametrize(
    "flags",
    [
        ["--features", "bad"],
        ["--features", "group", "--feature-format", "group={:.2f}"],
        ["--heavy", "bad=1"],
        ["--width", "1000000"],
    ],
)
def test_failed_validation_preserves_destination(source, tmp_path, flags):
    """Preview validation errors leave existing files intact and stdout clean."""
    _, path = source
    dest = tmp_path / "existing.txt"
    dest.write_text("keep me")
    status, out, err = run("-i", path, "--pass-through", "-o", dest, *flags)
    assert status == 1 and not out
    assert dest.read_text() == "keep me"
    assert "Error:" in err


def test_serialization_failure_is_atomic(source, tmp_path, monkeypatch):
    """Even a successful preview cannot publish before tree serialization."""
    from toytree.cli import _node_data

    _, path = source
    dest = tmp_path / "existing.txt"
    dest.write_text("keep me")

    def failure(tree):
        raise ValueError("serialization failed")

    monkeypatch.setattr(_node_data, "portable_newick", failure)
    status, out, err = run("-i", path, "--pass-through", "-o", dest)
    assert status == 1 and not out and "serialization failed" in err
    assert dest.read_text() == "keep me"


def test_file_publication_failure_emits_no_tree(source, tmp_path, monkeypatch):
    """Failure during atomic replacement preserves the previous preview."""
    _, path = source
    dest = tmp_path / "existing.txt"
    dest.write_text("keep me")

    def failure(*args):
        raise OSError("replace failed")

    monkeypatch.setattr(os, "replace", failure)
    status, out, err = run("-i", path, "--pass-through", "-o", dest)
    assert status == 1 and not out and "replace failed" in err
    assert dest.read_text() == "keep me"
    assert not list(tmp_path.glob(".existing.txt.*"))


def test_stdout_and_saved_preview_modes(source, tmp_path):
    """Explicit '-' matches default preview; files are exact UTF-8 text."""
    _, path = source
    status, out, err = run("-i", path)
    assert (status, err) == (0, "")
    assert run("-i", path, "-o", "-") == (status, out, err)
    dest = tmp_path / "preview.txt"
    assert run("-i", path, "-o", dest) == (0, "", "")
    assert dest.read_bytes() == out.encode("utf-8")


def test_metadata_stdin_and_passthrough(source):
    """The metadata stream preserves the same semantic tree."""
    tree, _ = source
    proc = subprocess.run(
        [sys.executable, "-m", "toytree.cli.main", "view", "--pass-through"],
        input=metadata_bytes(tree),
        capture_output=True,
    )
    assert proc.returncode == 0, proc.stderr
    restored = toytree.tree(proc.stdout.decode())
    assert snapshot(restored) == snapshot(tree)
    assert "─" in proc.stderr.decode()


def test_text_stdin_passthrough(source):
    """Implicit stdin accepts metadata-containing text and leaves stdout parseable."""
    tree, path = source
    proc = subprocess.run(
        [sys.executable, "-m", "toytree.cli.main", "view", "--pass-through"],
        input=path.read_text(),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert snapshot(toytree.tree(proc.stdout)) == snapshot(tree)


class Terminal(io.StringIO):
    """Test stream with an explicit terminal identity and encoding."""

    encoding = "utf-8"

    def isatty(self):
        """Represent an attached terminal."""
        return True

    def fileno(self):
        """Return a distinguishable descriptor."""
        return 123


def test_preview_stream_width_and_redirected_determinism(source, monkeypatch, tmp_path):
    """Only the actual preview terminal determines automatic width."""
    _, path = source
    seen = []

    def size(fd):
        seen.append(fd)
        return os.terminal_size((40, 20))

    monkeypatch.setattr(os, "get_terminal_size", size)
    terminal = Terminal()
    with redirect_stdout(io.StringIO()), redirect_stderr(terminal):
        assert main(shlex.join(["view", "-i", str(path), "--pass-through"])) == 0
    assert seen == [123]
    assert (
        terminal.getvalue()
        == get_ascii_or_unicode(toytree.tree(path), width=40, charset="unicode") + "\n"
    )
    seen.clear()
    with redirect_stdout(terminal):
        args = get_parser_view().parse_args(
            ["-i", str(path), "-o", str(tmp_path / "p.txt")]
        )
        cli_view.run_view(args)
    assert seen == []
    run("-i", path)
    assert seen == []


def test_encoding_error_does_not_emit_tree(source):
    """Unsupported terminal encodings produce an actionable preflight error."""
    _, path = source

    class AsciiStream(Terminal):
        encoding = "ascii"

    preview = AsciiStream()
    out = io.StringIO()
    args = get_parser_view().parse_args(["-i", str(path), "--pass-through"])
    with redirect_stdout(out), redirect_stderr(preview):
        with pytest.raises(ValueError, match="save with -o preview.txt"):
            cli_view.run_view(args)
    assert out.getvalue() == preview.getvalue() == ""


def test_broken_pipe_propagates(source):
    """The handler lets the CLI's existing BrokenPipeError policy handle closure."""
    _, path = source

    class Closed(io.StringIO):
        def write(self, value):
            raise BrokenPipeError()

    with redirect_stdout(Closed()):
        with pytest.raises(BrokenPipeError):
            cli_view.run_view(get_parser_view().parse_args(["-i", str(path)]))


def test_schema_and_help_are_lazy():
    """Discovery has grouped help, lowercase types, examples, and no runtime imports."""
    for flag in ["--schema", "--help"]:
        code = f"""
import sys
from toytree.cli.main import main
try:
    main('view {flag}')
except SystemExit as exc:
    assert exc.code == 0
assert not any(k.startswith(('numpy', 'pandas', 'toyplot', 'toytree.core',
                            'toytree.io', 'toytree.drawing')) for k in sys.modules)
"""
        proc = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True
        )
        assert proc.returncode == 0, proc.stderr
        if flag == "--schema":
            record = json.loads(proc.stdout)
            assert record["data_format"]["pass_through"] == "metadata-newick"
            flags = [f for opt in record["options"] for f in opt["flags"]]
            assert "--highlight-nodes" in flags and "--pass-through" in flags
        else:
            assert "Features and selection:" in proc.stdout
            assert "--features feature" in proc.stdout
            assert "Examples\n--------" in proc.stdout
            assert "rt -n 20" not in proc.stdout


def test_load_view_draw_and_set_view_get_pipelines(tmp_path):
    """Documented shell pipelines carry data into inspection and plotting."""
    table = tmp_path / "traits.tsv"
    table.write_text("name\thabitat\na\tforest\nb\tgrassland\nc\tforest\n")
    tree = tmp_path / "tree.nwk"
    tree.write_text("((a,b),c);")
    graphic = tmp_path / "figure.svg"
    base = shlex.join([sys.executable, "-m", "toytree.cli.main"])
    command = (
        f"{base} load-data -i {tree} --table {table} "
        f"| {base} view --features idx habitat --pass-through "
        f"| {base} draw --tip-labels-colors habitat -o {graphic}"
    )
    proc = subprocess.run(
        ["bash", "-o", "pipefail", "-c", command], capture_output=True, text=True
    )
    assert proc.returncode == 0, proc.stderr
    assert "<svg" in graphic.read_text() and "habitat" in proc.stderr
    command = (
        f"{base} set-data -i {tree} -f X --set a=001 --dtype str "
        f"| {base} view --pass-through --tip-labels X "
        f"| {base} get-data -f X --json"
    )
    proc = subprocess.run(
        ["bash", "-o", "pipefail", "-c", command], capture_output=True, text=True
    )
    assert proc.returncode == 0, proc.stderr
    assert json.loads(proc.stdout)["kind"] == "toytree.node-data"
    assert "001" in proc.stdout and "001" in proc.stderr


def test_overflow_and_root_diagnostics_are_stderr_only(source):
    """Passthrough output remains parseable when preview warnings are emitted."""
    tree, path = source
    status, out, err = run(
        "-i",
        path,
        "--pass-through",
        "--width",
        "2",
        "--highlight-nodes",
        f"idx:{tree.nnodes - 1}",
    )
    assert status == 0 and snapshot(toytree.tree(out)) == snapshot(tree)
    assert "root has no incoming branch" in err and "exceeding target width" in err
    assert "Warning:" not in out


def test_closed_consumer_exits_cleanly(tmp_path):
    """The public CLI handles a real broken pipe without traceback noise."""
    # Closing the read end before spawning makes EPIPE deterministic.
    read_fd, write_fd = os.pipe()
    os.close(read_fd)
    proc = subprocess.Popen(
        [sys.executable, "-m", "toytree.cli.main", "view", "-i", "(a,b);"],
        stdout=write_fd,
        stderr=subprocess.PIPE,
    )
    os.close(write_fd)
    _, error = proc.communicate(timeout=30)
    assert proc.returncode == 141
    assert not error


def test_runtime_view_does_not_import_plotting():
    """Even actual previews need no plotting or inference implementation."""
    code = """
import sys
from toytree.cli.main import main
assert main('view -i "(a,b);" --features idx --heavy "idx=0"') == 0
assert not any(k.startswith(('toyplot', 'toytree.drawing', 'toytree.pcm'))
               for k in sys.modules)
"""
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
