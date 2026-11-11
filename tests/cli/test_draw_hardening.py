"""Input preservation and validation parity for direct and replayed drawings."""

import io
import json
import os
import shlex
from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy

import pytest

import toytree
from docs.cli_docs import normalize_svg
from toytree.cli import _tree_transport
from toytree.cli._figure_registry import check, draw_schema
from toytree.cli.cli_figure import execute_spec, make_spec, validate_spec
from toytree.cli.main import main


def run(*args):
    """Capture public CLI output without mixing diagnostics and figure data."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        status = main(shlex.join(list(map(str, args))))
    return status, out.getvalue(), err.getvalue()


@pytest.mark.parametrize("alias", ["same", "symlink", "hardlink", "relative", "suffix"])
@pytest.mark.parametrize("spec", [True, False])
def test_draw_protects_input_before_read(tmp_path, monkeypatch, alias, spec):
    """Both export modes protect resolved paths and filesystem aliases."""
    source = tmp_path / ("tree.nwk" if spec else "tree.svg")
    content = "((a:1,b:1):1,c:2);"
    source.write_text(content)
    output = source
    if alias == "relative":
        monkeypatch.chdir(tmp_path)
        output = source.name
    elif alias in {"symlink", "hardlink"}:
        output = tmp_path / ("alias.nwk" if spec else "alias.svg")
        if alias == "symlink":
            output.symlink_to(source)
        else:
            os.link(source, output)
    elif alias == "suffix":
        # --spec keeps its exact filename; graphics resolve -f first.
        output = source if spec else source.with_suffix(".pdf")
    flags = ["--spec"] if spec else ["-f", "svg"]
    monkeypatch.setattr(
        _tree_transport, "read_tree_auto", lambda *a, **k: pytest.fail("read input")
    )
    status, out, err = run("draw", "-i", source, "-o", output, *flags)
    assert status != 0 and not out and "cannot overwrite the input tree" in err
    assert source.read_text() == content


@pytest.mark.parametrize(
    "flags",
    [
        ["--layout", "invalid"],
        ["--layout", "c0"],
        ["--layout", "c0-361"],
        ["--node-labels", "name", "--node-labels-format", "{"],
        ["--edge-labels", "dist", "--edge-labels-format", "{1}"],
        ["--tip-labels", "name", "--tip-labels-format", "{named}"],
    ],
)
def test_bad_instructions_never_read_input(monkeypatch, flags):
    """Known syntax errors must not wait on stdin or fetch a URL."""
    monkeypatch.setattr(
        _tree_transport, "read_tree_auto", lambda *a, **k: pytest.fail("read input")
    )
    for mode in (["--spec"], ["-f", "svg"]):
        status, out, err = run(
            "draw", "-i", "https://invalid.example/tree", *mode, *flags
        )
        assert status != 0 and not out and err


@pytest.mark.parametrize(
    "flags",
    [
        ["--node-labels", "missing"],
        ["--tip-labels", "name", "--tip-labels-format", "{:.2f}"],
        ["--node-sizes", "1", "2"],
    ],
)
def test_spec_checks_tree_values_without_canvas(tmp_path, monkeypatch, flags):
    """Reject bad features, values and array lengths before JSON publication."""
    import toyplot

    output = tmp_path / "figure.json"
    output.write_text("original")
    monkeypatch.setattr(
        toyplot, "Canvas", lambda *a, **k: pytest.fail("created canvas")
    )
    status, out, err = run("draw", "-i", "(a,b);", "--spec", "-o", output, *flags)
    assert status != 0 and not out and err
    assert output.read_text() == "original"


def test_spec_preserves_instructions_and_metadata():
    """Disposable validation must not materialize mappings or contextual masks."""
    tree = toytree.tree("((a:1,b:1)95:1,c:2):0.5;")
    tree = tree.set_node_data(
        "habitat", {0: "forest", 1: "grassland"}, metadata={"type": "categorical"}
    )
    arguments = {
        "layout": " C350-10 ",
        "edge_labels": {"feature": "support", "format": "{:.0f}"},
    }
    original = deepcopy(arguments)
    spec = make_spec(tree, arguments)
    assert arguments == original
    assert spec["draw"]["edge_mask"] is None
    assert spec["draw"]["edge_labels"] == arguments["edge_labels"]
    restored = toytree.tree(spec["tree"])
    assert restored.feature_metadata == tree.feature_metadata
    assert restored.treenode.dist == tree.treenode.dist
    assert execute_spec(spec)[2].layout == "c350-10"


@pytest.mark.parametrize(
    "arguments",
    [
        {"layout": "invalid"},
        {"layout": "c0"},
        {"node_labels": {"feature": "dist", "format": "{"}},
    ],
)
def test_replay_checks_bad_instructions(arguments):
    """Saved instructions cannot bypass the same syntax validation."""
    spec = make_spec(toytree.tree("(a,b);"), {})
    spec["draw"].update(arguments)
    with pytest.raises((ValueError, toytree.utils.ToytreeError)):
        validate_spec(spec)
    with pytest.raises((ValueError, toytree.utils.ToytreeError)):
        execute_spec(spec)


def test_direct_replay_python_svg_agree(tmp_path):
    """Valid explicit formatting retains identical normalized SVG coordinates."""
    tree = toytree.tree("((a:1,b:1)95:1,c:2):0.5;")
    source = tmp_path / "tree.nwk"
    tree.write(source, include_metadata=True)
    direct, replay, python = [
        tmp_path / f"{name}.svg" for name in ["direct", "replay", "python"]
    ]
    flags = [
        "--layout",
        "c350-10",
        "--edge-labels",
        "support",
        "--edge-labels-format",
        "{:.0f}",
    ]
    status, _, err = run("draw", "-i", source, "-o", direct, *flags)
    assert status == 0, err
    status, text, err = run("draw", "-i", source, "--spec", *flags)
    assert status == 0, err
    specfile = tmp_path / "figure.json"
    specfile.write_text(text)
    status, _, err = run("render", "-i", specfile, "-o", replay)
    assert status == 0, err
    spec = json.loads(text)
    from toytree.cli.cli_figure import adapt

    canvas, _, _ = tree.draw(**{k: adapt(v, k) for k, v in spec["draw"].items()})
    canvas.style["background-color"] = "white"
    toytree.save(canvas, python)
    assert (
        normalize_svg(direct.read_text())
        == normalize_svg(replay.read_text())
        == normalize_svg(python.read_text())
    )


def test_schema_describes_layouts_and_output():
    """Discovery records syntax, inheritance and input-file protection."""
    schema = draw_schema()
    assert "pattern" in schema["properties"]["layout"]
    assert "protection" in schema["x-cli-output"]
    for layout in ["r", "unr", " C350-10 ", None]:
        check({"layout": layout}, schema)
    with pytest.raises(ValueError):
        check({"layout": "unknown"}, schema)


@pytest.mark.parametrize("spec", [True, False])
def test_publication_failure_preserves_files(tmp_path, monkeypatch, spec):
    """Staged output failures retain both the tree and existing destination."""
    source = tmp_path / "tree.nwk"
    source.write_text("(a:1,b:1);")
    output = tmp_path / ("figure.json" if spec else "figure.svg")
    output.write_text("original")
    output.chmod(0o640)
    flags = ["--spec"] if spec else []

    def fail(*args):
        raise OSError("replace failed")

    monkeypatch.setattr(os, "replace", fail)
    status, out, err = run("draw", "-i", source, "-o", output, *flags)
    assert status != 0 and out == "" and "replace failed" in err
    assert source.read_text() == "(a:1,b:1);"
    assert output.read_text() == "original"
    assert output.stat().st_mode & 0o777 == 0o640
    assert not list(tmp_path.glob(".figure.*"))


def test_graphic_export_failure_never_publishes(tmp_path, monkeypatch):
    """A failed graphic exporter cannot replace a previously saved figure."""
    output = tmp_path / "figure.svg"
    output.write_text("original")

    def fail(*args, **kwargs):
        raise ValueError("export failed")

    monkeypatch.setattr(toytree, "save", fail)
    status, out, err = run("draw", "-i", "(a,b);", "-o", output)
    assert status != 0 and not out and "export failed" in err
    assert output.read_text() == "original"


def test_nonfile_sources_and_file_modes(tmp_path, monkeypatch):
    """File protection does not stat URLs or long inline tree text as paths."""
    tree = toytree.tree("(a,b);")
    monkeypatch.setattr(_tree_transport, "read_tree_auto", lambda *a, **k: tree)
    output = tmp_path / "figure.json"
    output.write_text("original")
    output.chmod(0o640)
    for source in [
        "(" + "a," * 2000 + "b);",
        "a" * 5000 + ";",
        "https://example.invalid/tree",
        "-",
    ]:
        status, out, err = run("draw", "-i", source, "--spec", "-o", output)
        assert status == 0 and not out, err
        assert output.stat().st_mode & 0o777 == 0o640
        assert json.loads(output.read_text())["kind"] == "toytree.figure"


def test_annotation_pipeline_rejects_format_before_input(monkeypatch):
    """Annotation instructions share syntax validation without reading JSON."""
    from toytree.cli import cli_figure

    monkeypatch.setattr(
        cli_figure, "read_spec", lambda *a, **k: pytest.fail("read spec")
    )
    status, out, err = run(
        "annotate", "edge-labels", "--labels", "dist", "--labels-format", "{"
    )
    assert status != 0 and not out and "format" in err
