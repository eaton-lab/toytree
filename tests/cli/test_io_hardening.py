"""Early export validation, discovery, portable values, and atomic publication."""

import io
import json
import math
import os
import shlex
import stat
import subprocess
import sys
from contextlib import redirect_stdout
from pathlib import Path

import pytest

import toytree
from toytree.cli import _publication
from toytree.cli._tree_transport import write_tree_output
from toytree.cli.cli_io import run_io
from toytree.cli.main import main
from toytree.cli.subparsers import get_parser_io
from toytree.utils import ToytreeError

SOURCE = "((a:0.1,b:1.25)90:2,c:3)100:0.5;"


def run(*options):
    """Execute the real parser/runtime while capturing the tree stream."""
    args = get_parser_io().parse_args(list(options))
    stream = io.StringIO()
    with redirect_stdout(stream):
        run_io(args)
    return stream.getvalue()


@pytest.mark.parametrize(
    "flags",
    [
        ["--index", "-1"],
        ["--features-formatter", "bad"],
        ["--features-formatter", "%q"],
        ["--features-formatter", "{wrong}"],
        ["--in-feature-delim", ""],
        ["--in-feature-assignment", ""],
        ["--features-delim", ""],
        ["--features-assignment", ""],
        ["--features-pack", ""],
        ["--features-delim", "=", "--features-assignment", "="],
        ["--in-feature-delim", "=", "--in-feature-assignment", "="],
        ["--features-pack", ","],
        ["--features-pack", "="],
        ["-x", "--include-metadata"],
        ["-s", "-L", "support"],
        ["-l", "-L", "dist"],
        ["-s", "--write-single-feature", "support"],
        ["-l", "--write-single-feature", "dist"],
        ["--nexus", "--write-single-feature", "trait"],
        ["-o", "output.nex", "--write-single-feature", "trait"],
    ],
)
def test_option_errors_precede_reading_and_leave_stdout_empty(
    flags, monkeypatch, capsys
):
    """Invalid independent settings must not read a file or wait for stdin."""
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **k: pytest.fail("read input"),
    )
    assert main(shlex.join(["io", *flags])) == 1
    result = capsys.readouterr()
    assert result.out == ""
    assert result.err.startswith("Error:")


@pytest.mark.parametrize("case", ["directory", "missing-parent"])
def test_destination_preflight(tmp_path, case, monkeypatch):
    """Reject unusable destination shapes before reading input."""
    path = tmp_path if case == "directory" else tmp_path / "absent" / "out.nwk"
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **k: pytest.fail("read input"),
    )
    with pytest.raises(ToytreeError, match="output destination"):
        run("-o", str(path))


@pytest.mark.parametrize(
    "flags,kwargs",
    [
        ([], {"include_metadata": True}),
        (["-m"], {"include_metadata": False}),
        (["-x"], {"include_metadata": False, "features": []}),
        (
            ["-x", "-s"],
            {"include_metadata": False, "features": [], "internal_labels": None},
        ),
        (
            ["-x", "-l"],
            {"include_metadata": False, "features": [], "dist_formatter": None},
        ),
        (
            ["-x", "-s", "-l"],
            {
                "include_metadata": False,
                "features": [],
                "dist_formatter": None,
                "internal_labels": None,
            },
        ),
        (["--nexus"], {"include_metadata": True, "nexus": True}),
        (["-m", "--nexus"], {"include_metadata": False, "nexus": True}),
        (
            ["-L", "name"],
            {
                "include_metadata": True,
                "internal_labels": "name",
                "features": ["trait", "support"],
            },
        ),
        (
            ["-x", "-L", "name"],
            {"include_metadata": False, "internal_labels": "name", "features": []},
        ),
        (
            ["-x", "--write-single-feature", "trait"],
            {
                "include_metadata": False,
                "features": [],
                "write_single_feature": "trait",
            },
        ),
    ],
)
def test_exports_match_public_writer(tmp_path, flags, kwargs):
    """Compare each CLI policy with the equivalent public writer settings."""
    tree = toytree.tree(SOURCE).set_node_data("name", {3: "Inner", 4: "Root"})
    tree = tree.set_node_data("trait", {0: "A", 1: "B", 3: "A"})
    path = tmp_path / "input.nwk"
    path.write_text(tree.write(features=["trait"], include_metadata=True))
    options = {"features": ["trait"], **kwargs}
    expected = tree.write(**options) + "\n"
    assert run("-i", str(path), *flags) == expected


@pytest.mark.parametrize(
    "prefix,delim,assignment,pack",
    [
        ("&&NHX:", ":", "=", "|"),
        ("", ",", "=", "|"),
        ("&", ";;", "=>", "||"),
    ],
)
@pytest.mark.parametrize("metadata", [True, False])
def test_custom_syntax_round_trips(prefix, delim, assignment, pack, metadata, tmp_path):
    """Keep supported prefixes and multi-character syntax with matching parsing."""
    tree = toytree.tree(SOURCE).set_node_data("X", default=[0.25, 0.75])
    tree = tree.set_node_data("Y", default=2.5)
    source = tmp_path / "source.nwk"
    source.write_text(tree.write(features=["X", "Y"], include_metadata=True))
    text = run(
        "-i",
        str(source),
        "-fp",
        prefix,
        "-fd",
        delim,
        "-fa",
        assignment,
        "-fk",
        pack,
        *([] if metadata else ["-m"]),
    )
    parsed = toytree.tree(
        text,
        feature_prefix=prefix,
        feature_delim=delim,
        feature_assignment=assignment,
        feature_unpack=pack,
    )
    assert [n.X for n in parsed] == [[0.25, 0.75]] * tree.nnodes
    assert [n.Y for n in parsed] == [2.5] * tree.nnodes
    # Exercise the CLI input controls with the same syntax, too.
    reparsed = toytree.tree(
        run("-i", text, "-ifp", prefix, "-ifd", delim, "-ifa", assignment, "-ifu", pack)
    )
    assert [n.X for n in reparsed] == [n.X for n in parsed]


def test_empty_input_unpack_preserves_literal_text():
    """Empty input unpack disables list inference without disabling metadata."""
    result = toytree.tree(
        run("-i", "(a[state=left|right]:1,b:1);", "-ifp", "", "-ifu", "")
    )
    assert result[0].state == "left|right"


def assert_value(actual, expected):
    """Compare supported Python types and floats exactly, including signed zero."""
    assert type(actual) is type(expected)
    if isinstance(expected, float):
        if math.isnan(expected):
            assert math.isnan(actual)
        else:
            assert actual == expected
            assert math.copysign(1.0, actual) == math.copysign(1.0, expected)
    elif isinstance(expected, (tuple, list)):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            assert_value(a, b)
    elif isinstance(expected, dict):
        assert list(actual) == list(expected)
        for key in expected:
            assert_value(actual[key], expected[key])
    else:
        assert actual == expected


@pytest.mark.parametrize("nexus", [False, True])
def test_exact_metadata_cycles_with_structural_alignment(tmp_path, nexus):
    """Preserve duplicate names, sparse data, root values, types, and state order."""
    tree = toytree.tree("(('a b':0.1,'a b':1.0000000000000002)90:2,c:3)100:0.5;")
    tree = tree.set_node_data(
        "group",
        {0: "02", 1: "01", 3: "01"},
        metadata={"type": "categorical", "state_labels": ["02", "01"]},
    )
    tree = tree.set_node_data(
        "posterior",
        {3: [0.2, 0.8]},
        metadata={
            "association": "edge",
            "type": "probabilities",
            "state_labels": ["02", "01"],
            "notes": {"source": "demo"},
        },
    )
    tree[0].values = {
        "integer": 2**80,
        "zero": -0.0,
        "container": (True, None, ["", "001", "μ"]),
        "nonfinite": [float("nan"), float("inf"), -float("inf")],
    }
    tree[1].sparse = None
    tree[-1].root_only = ("stem", 0.5)
    path = tmp_path / ("tree.nex" if nexus else "tree.nwk")
    path.write_text(
        tree.write(
            features=set(tree.features) - {"idx", "height"}, include_metadata=True
        )
    )
    for _ in range(2):
        assert run("-i", str(path), "-o", str(path)) == ""
        restored = toytree.tree(path)
        assert restored.feature_metadata == tree.feature_metadata
        for original, actual in zip(
            tree.traverse("preorder"), restored.traverse("preorder")
        ):
            assert [n.idx for n in original.children] == [
                n.idx for n in actual.children
            ]
            for feature in [
                "name",
                "dist",
                "support",
                "group",
                "posterior",
                "values",
                "sparse",
                "root_only",
            ]:
                assert hasattr(original, feature) == hasattr(actual, feature)
                if hasattr(original, feature):
                    assert_value(getattr(actual, feature), getattr(original, feature))


@pytest.mark.parametrize("destination", ["str", "path", "stdout", "dash"])
def test_shared_helper_output_modes(tmp_path, capsys, destination):
    """The helper accepts strings, Paths, and both stdout conventions."""
    tree = toytree.tree(SOURCE)
    path = tmp_path / "output.nwk"
    target = {"str": str(path), "path": path, "stdout": None, "dash": "-"}[destination]
    write_tree_output(tree, target)
    captured = capsys.readouterr()
    text = captured.out if destination in {"stdout", "dash"} else path.read_text()
    assert (
        text
        == tree.write(
            features=set(tree.features) - {"idx", "height"}, include_metadata=True
        )
        + "\n"
    )
    if destination in {"str", "path"}:
        assert captured.out == ""


@pytest.mark.parametrize(
    "command", ["io", "root midpoint", "rtree unittree -n 4 --seed 3"]
)
@pytest.mark.parametrize("failure", ["write", "replace"])
def test_shared_failure_protects_all_callers(
    tmp_path, monkeypatch, capsys, command, failure
):
    """Partial temporary writes and failed replacements never truncate destinations."""
    dest = tmp_path / "output.nwk"
    dest.write_bytes(b"original\n")
    dest.chmod(0o640)
    options = shlex.split(command) + ["-o", str(dest)]
    if not command.startswith("rtree"):
        options += ["-i", SOURCE]
    if failure == "replace":

        def broken_replace(*args):
            raise OSError("injected replacement failure")

        monkeypatch.setattr(_publication.os, "replace", broken_replace)
    else:
        real = _publication.tempfile.NamedTemporaryFile

        class BrokenWrite:
            def __init__(self, *a, **k):
                self.file = real(*a, **k)
                self.name = self.file.name

            def __enter__(self):
                return self

            def write(self, value):
                self.file.write(value[:8])
                raise OSError("injected partial write")

            def __exit__(self, *args):
                self.file.close()

        monkeypatch.setattr(_publication.tempfile, "NamedTemporaryFile", BrokenWrite)
    assert main(shlex.join(options)) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "injected" in captured.err
    assert dest.read_bytes() == b"original\n"
    assert stat.S_IMODE(dest.stat().st_mode) == 0o640
    assert list(tmp_path.iterdir()) == [dest]


def test_serialization_failure_precedes_publication(tmp_path, monkeypatch, capsys):
    """Unsupported values never reach publication, even with an existing file."""
    tree = toytree.tree(SOURCE)
    tree[0].bad = object()
    dest = tmp_path / "tree.nwk"
    dest.write_text("original")
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto", lambda *a, **k: tree
    )
    assert main(shlex.join(["io", "-i", SOURCE, "-o", str(dest)])) == 1
    assert capsys.readouterr().out == ""
    assert dest.read_text() == "original"
    assert list(tmp_path.iterdir()) == [dest]


def test_atomic_replacement_preserves_mode_and_same_path(tmp_path):
    """Successful in-place conversion preserves file permissions and source data."""
    path = tmp_path / "tree.nwk"
    path.write_text(SOURCE)
    path.chmod(0o640)
    run("-i", str(path), "-o", str(path))
    assert stat.S_IMODE(path.stat().st_mode) == 0o640
    assert toytree.tree(path).treenode.dist == 0.5
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize("flags", [[], ["-i", "-"]])
def test_stdin_and_stdout_dash(flags, monkeypatch):
    """Implicit and explicit stdin use the same complete export as inline input."""
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(SOURCE.encode())))
    assert run(*flags, "-o", "-") == run("-i", SOURCE)


def test_url_reader_is_shared(monkeypatch):
    """URL transport remains the public parser's responsibility."""
    from toytree.io.src.trees import parse

    seen = []
    real = parse.parse_tree_object

    def mocked(source, **kwargs):
        seen.append(source)
        return real(SOURCE, **kwargs)

    monkeypatch.setattr(parse, "parse_tree_object", mocked)
    assert toytree.tree(run("-i", "https://example.org/tree.nwk")).treenode.dist == 0.5
    assert seen == ["https://example.org/tree.nwk"]


@pytest.mark.parametrize(
    "suffix,nexus", [(".NEX", True), (".nexus", True), (".nwk", False)]
)
def test_suffix_inference_retains_exact_filename(tmp_path, suffix, nexus):
    """Case-insensitive NEXUS suffixes select format without renaming the path."""
    dest = tmp_path / ("tree" + suffix)
    run("-i", SOURCE, "-o", str(dest))
    assert dest.read_text().startswith("#NEXUS") == nexus
    assert list(tmp_path.iterdir()) == [dest]
    # Explicit format wins but still does not rewrite the filename.
    run("-i", SOURCE, "-o", str(dest), "--nexus")
    assert dest.read_text().startswith("#NEXUS")
    assert run("-i", SOURCE, "--nexus", "-o", "-").startswith("#NEXUS")


def test_schema_is_lazy_and_describes_modes():
    """Discovery has usable defaults without loading scientific dependencies."""
    code = """
import sys
from toytree.cli.main import main
try:
    main('io --schema')
except SystemExit as exc:
    assert exc.code == 0
assert not any(name in sys.modules for name in ('numpy', 'scipy', 'pandas', 'toyplot'))
"""
    process = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert process.returncode == 0, process.stderr
    record = json.loads(process.stdout)
    assert record["kind"] == "toytree.cli-schema"
    assert record["data_format"]["defaults"]["include_metadata"] is True
    assert record["data_format"]["defaults"]["features_formatter"] == "auto"
    assert set(record["data_format"]["modes"]) == {"metadata", "extended", "plain"}
    flags = [f for option in record["options"] for f in option["flags"]]
    assert "--include-metadata" not in flags
    assert "--no-include-metadata" not in flags
    assert "--schema" in flags
    assert "-I" in flags and "-L" in flags


def test_every_help_example_runs(tmp_path):
    """Run export and pipeline examples against representative named trees."""
    tree = toytree.tree(SOURCE).set_node_data("name", {3: "Inner", 4: "Root"})
    (tmp_path / "TRE.nwk").write_text(tree.write(include_metadata=True))
    (tmp_path / "TREES.nwk").write_text(tree.write() + "\n" + tree.write() + "\n")
    env = {
        **os.environ,
        "PATH": str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
    }
    examples = [
        line[2:]
        for line in get_parser_io().format_help().splitlines()
        if line.startswith("$ ")
    ]
    assert len(examples) == 7
    for command in examples:
        result = subprocess.run(
            ["bash", "-o", "pipefail", "-c", command],
            cwd=tmp_path,
            env=env,
            text=True,
            capture_output=True,
        )
        assert result.returncode == 0, (command, result.stderr)
    assert "metadata_v2=" in (tmp_path / "SAVED.nwk").read_text()
    assert "[" not in (tmp_path / "PLAIN.nwk").read_text()
    assert ")" in (tmp_path / "TOPOLOGY.nwk").read_text()
    assert ":" not in (tmp_path / "TOPOLOGY.nwk").read_text()
    assert (tmp_path / "TRE.nex").read_text().startswith("#NEXUS")
