"""Early instruction checks and protected publication for terminal previews."""

import io
import json
import os
import shlex
import subprocess
import sys
from contextlib import redirect_stderr, redirect_stdout

import pytest

import toytree
from toytree.cli import _tree_transport
from toytree.cli.main import main
from toytree.cli.subparsers import get_parser_view
from toytree.utils.src.ascii_unicode import get_ascii_or_unicode


def run(*args):
    """Run the public dispatcher with separate output streams."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        status = main(shlex.join(["view", *map(str, args)]))
    return status, out.getvalue(), err.getvalue()


@pytest.mark.parametrize(
    "flags, message",
    [
        (["-w", "1"], "width"),
        (["-w", "0"], "width"),
        (["-w", "-3"], "width"),
        (["--pass-through", "-o", "-"], "conflicts"),
        (["--heavier"], "requires"),
        (["-f", "dist", "dist"], "unique"),
        (["--feature-format", "dist={:.2f}"], "displayed"),
        (
            [
                "-f",
                "dist",
                "--feature-format",
                "dist={}",
                "--feature-format",
                "dist={}",
            ],
            "unique",
        ),
        (["-f", "dist", "--feature-format", "dist"], "feature=fmt"),
        (["-f", "dist", "--feature-format", "dist={"], "format"),
        (["--tip-labels", "false", "--tip-labels-format", "{}"], "visible"),
        (["--tip-labels-format", "{name}"], "format"),
        (["--tip-labels-format", "{1}"], "format"),
        (["-n", "idx:no"], "index selector"),
        (["-n", "~["], "regex"),
        (["-n", ""], "nonempty"),
        (["--heavy", "support==2"], "operator"),
        (["--heavy", 'name="unfinished'], "quoted"),
        (["--heavy", "name="], "selector"),
        (["--heavy", "name= "], "value"),
        (["--heavy", "support>null"], "finite"),
        (["--heavy", "name=[1]"], "scalar"),
    ],
)
def test_invalid_instructions_never_read_input(monkeypatch, flags, message):
    """Reject tree-independent errors without contacting an input source."""

    def forbidden(*args, **kwargs):
        pytest.fail("invalid instruction read input")

    monkeypatch.setattr(_tree_transport, "read_tree_auto", forbidden)
    status, out, err = run("-i", "https://example.invalid/tree", *flags)
    assert status != 0 and out == ""
    assert message in err


@pytest.mark.parametrize("kind", ["same", "relative", "symlink", "hardlink"])
def test_input_aliases_protected_before_read(tmp_path, monkeypatch, kind):
    """Protect original tree bytes through every filesystem alias."""
    source = tmp_path / "tree.nwk"
    content = "((a:1,b:1):1,c:2);"
    source.write_text(content)
    output = source
    if kind == "relative":
        monkeypatch.chdir(tmp_path)
        output = "tree.nwk"
    elif kind == "symlink":
        output = tmp_path / "alias"
        output.symlink_to(source)
    elif kind == "hardlink":
        output = tmp_path / "alias"
        os.link(source, output)
    monkeypatch.setattr(
        _tree_transport, "read_tree_auto", lambda *a, **k: pytest.fail("read input")
    )
    status, out, err = run("-i", source, "-o", output, "--pass-through")
    assert status != 0 and not out and "cannot overwrite" in err
    assert source.read_text() == content
    assert not list(tmp_path.glob(".*tree*"))


@pytest.mark.parametrize("directory", [True, False])
def test_bad_destinations_before_read(tmp_path, monkeypatch, directory):
    """Reject unusable output paths before consuming input."""
    output = tmp_path if directory else tmp_path / "missing" / "preview.txt"
    monkeypatch.setattr(
        _tree_transport, "read_tree_auto", lambda *a, **k: pytest.fail("read input")
    )
    status, out, err = run("-i", "(a,b);", "-o", output)
    assert status != 0 and not out and "directory" in err


def test_mode_preserved_and_atomic_failure(tmp_path, monkeypatch):
    """Preserve permissions and original output after replacement failure."""
    output = tmp_path / "preview.txt"
    output.write_text("original")
    output.chmod(0o640)
    status, out, err = run("-i", "(a,b);", "-o", output)
    assert status == 0 and not out and not err
    assert output.stat().st_mode & 0o777 == 0o640
    before = output.read_bytes()

    def fail(*args):
        raise OSError("publication failed")

    monkeypatch.setattr(os, "replace", fail)
    status, out, err = run("-i", "(a,b);", "-o", output, "--pass-through")
    assert status != 0 and not out and "publication failed" in err
    assert output.read_bytes() == before
    assert not list(tmp_path.glob(".preview.txt.*"))


def test_inline_and_url_inputs_not_probed_as_paths(tmp_path, monkeypatch):
    """Handle non-file sources without path-length errors."""
    tree = toytree.tree("(a,b);")
    monkeypatch.setattr(_tree_transport, "read_tree_auto", lambda *a, **k: tree)
    for source in [
        "(" + "a," * 2000 + "b);",
        "https://example.invalid/tree",
        "a" * 5000 + ";",
    ]:
        status, out, err = run("-i", source, "-o", tmp_path / "preview.txt")
        assert status == 0, err
        assert not out


def test_cli_python_parity_and_union():
    """Render the same union of selections through both entrypoints."""
    source = "((a:1,b:2):3,c:4);"
    flags = [
        "-i",
        source,
        "-f",
        "idx",
        "dist",
        "--feature-format",
        "dist={:.1f}",
        "-n",
        "idx:0",
        "name:a",
        "--heavy",
        "idx=1",
        "--heavier",
        "-a",
    ]
    status, out, err = run(*flags)
    expected = get_ascii_or_unicode(
        toytree.tree(source),
        features=["idx", "dist"],
        feature_formats={"dist": "{:.1f}"},
        highlight_nodes=["idx:0", "name:a"],
        heavy="idx=1",
        heavier=True,
        charset="ascii",
    )
    assert status == 0 and not err and out == expected + "\n"


def test_empty_predicate_and_root_warning():
    """Allow no matches and keep root warnings off tree stdout."""
    status, out, err = run("-i", "(a,b);", "--heavy", "idx<0", "--heavier")
    assert status == 0 and out and not err
    status, out, err = run("-i", "(a,b);", "-n", "idx:-1", "--pass-through")
    assert status == 0 and toytree.tree(out).ntips == 2
    assert "root has no incoming branch" in err


def test_schema_contract(capsys):
    """Expose routing, dependencies, bounds and short options."""
    with pytest.raises(SystemExit) as exc:
        get_parser_view().parse_args(["--schema"])
    assert exc.value.code == 0
    record = json.loads(capsys.readouterr().out)
    assert record["contract"]["width"]["maximum_cells"] == 1000000
    assert record["contract"]["dependencies"]["heavier"] == ["heavy or highlight_nodes"]
    assert "input_protection" in record["contract"]
    flags = {flag for opt in record["options"] for flag in opt["flags"]}
    assert {"-f", "-n"} <= flags


def test_every_help_example(tmp_path):
    """Execute the actual displayed examples, including shell pipelines."""
    (tmp_path / "tree.nwk").write_text("((a:1,b:1)96:1,c:2);")
    help_text = get_parser_view().format_help()
    commands = [line[2:] for line in help_text.splitlines() if line.startswith("$ ")]
    assert len(commands) == 6
    env = dict(
        os.environ,
        PATH=str(os.path.dirname(sys.executable)) + os.pathsep + os.environ["PATH"],
    )
    for command in commands:
        result = subprocess.run(
            ["bash", "-o", "pipefail", "-c", command],
            cwd=tmp_path,
            env=env,
            text=True,
            capture_output=True,
        )
        assert result.returncode == 0, (command, result.stderr)
    assert "<svg" in (tmp_path / "figure.svg").read_text()
    assert toytree.tree(tmp_path / "forwarded.nwk").ntips == 3
    assert "a" in (tmp_path / "preview.txt").read_text()
