"""Annotation help, early validation, selection adapters, and runnable examples."""

import io
import json
import re
import shlex
import sys
from pathlib import Path

import numpy as np
import pytest
from test_figure_pipeline import add, method_options, normalized, tree

import toytree
from toytree.cli._annotation_options import SHORT_OPTIONS
from toytree.cli._figure_registry import ANNOTATIONS, annotation_schema, check
from toytree.cli.cli_figure import adapt, execute_spec, make_spec, run_annotate
from toytree.cli.main import main, setup_parsers

PARSER = setup_parsers()
METHODS = (
    PARSER._subparsers._group_actions[0]
    .choices["annotate"]
    ._subparsers._group_actions[0]
    .choices
)


@pytest.mark.parametrize("method", ANNOTATIONS)
def test_help_and_short_options(method):
    """Keep readable grouped help and one shared alias vocabulary."""
    parser = METHODS[method]
    text = parser.format_help()
    assert "Examples\n--------" in text
    assert "Input / Output:" in text
    assert "Layer:" in text
    assert "Data / Appearance:" in text
    rows = text.split("Examples\n", 1)[0].splitlines()
    positions = []
    for line in rows:
        if line.startswith("  -"):
            match = re.search(r"\S  +(\S)", line)
            assert match, line
            positions.append(match.start(1))
            assert len(line) <= 120
    assert len(set(positions)) == 1
    assert positions[0] <= 48
    assert not any(line.startswith("    ") for line in rows)
    for action in parser._actions:
        if action.nargs != 0:
            assert action.metavar == action.metavar.lower()
        if action.dest in SHORT_OPTIONS:
            assert SHORT_OPTIONS[action.dest] in action.option_strings
    assert (
        "description"
        in annotation_schema(method)["properties"][
            next(iter(ANNOTATIONS[method]["parameters"]))
        ]
    )


@pytest.mark.parametrize(
    "options, error",
    [
        (["legend"], "requires --source"),
        (["legend", "--source", ""], "cannot be empty"),
        (["node-labels", "--id", " "], "cannot be empty"),
        (["node-labels", "--cmap", "Set2"], "requires --color-feature"),
        (["node-labels", "--color", "red", "--color-feature", "dist"], "either"),
        (
            ["node-labels", "--labels", "true", "--labels-format", "{:.0f}"],
            "label feature",
        ),
        (["node-labels", "--font-size", "-2"], "at least"),
        (["node-markers", "--size", "-1"], "unsupported value"),
        (["node-markers", "--opacity", "0.2", "2"], "unsupported value"),
        (["tip-bars", "--width", "1.2"], "at most"),
        (["tip-bars", "--width", "0"], "greater than"),
        (["tip-bars", "--data", "-1", "2"], "unsupported value"),
        (["tip-tiles", "--depth", "0"], "greater than"),
        (["tree-scale", "--scale", "0"], "greater than"),
        (["tree-scale", "--precision", "-1"], "at least"),
        (["tree-scale", "--label-center", "banana"], "invalid choice"),
        (
            ["color-scale", "--source", "a", "--orientation", "diagonal"],
            "invalid choice",
        ),
        (["color-scale", "--source", "a", "--limits", "3", "1"], "increasing"),
        (["legend", "--source", "a", "--offset", "3"], "array length"),
        (["node-labels", "--style", "fill"], "key=value"),
        (["node-labels", "--style", "fill="], "empty CSS value"),
        (["node-labels", "--style", "font-size=2", "font_size=3"], "duplicate CSS"),
        (["node-labels", "--output", ""], "nonempty"),
        (["--list", "node-labels"], "omit the method"),
    ],
)
def test_invalid_options_fail_before_input(options, error, monkeypatch, capsys):
    """Reject malformed instructions without consuming pipes or emitting JSON."""

    def unexpected(*args):
        pytest.fail("invalid options must fail before reading stdin")

    monkeypatch.setattr("toytree.cli.cli_figure.read_spec", unexpected)
    with pytest.raises(ValueError, match=error):
        run_annotate(PARSER.parse_args(["annotate", *options]))
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize(
    "method,flag", [("node-labels", "--font-size"), ("tip-tiles", "--offset")]
)
@pytest.mark.parametrize("number", ["nan", "inf", "-inf"])
def test_nonfinite_scalar_options(method, flag, number):
    """Reject nonfinite positions and text sizes during argument parsing."""
    with pytest.raises(SystemExit):
        PARSER.parse_args(["annotate", method, f"{flag}={number}"])


@pytest.mark.parametrize(
    "method", [m for m, entry in ANNOTATIONS.items() if entry["selection"]]
)
@pytest.mark.parametrize(
    "selection", ["all", "none", "nodes", "tips", "internal", "root"]
)
def test_selection_matches_python(method, selection, monkeypatch, capsys):
    """Compare each CLI selection with an explicit public API show-mask."""
    original = tree()
    options = method_options(method) + (
        ["--nodes", "0"] if selection == "nodes" else ["--show", selection]
    )
    spec = add(
        make_spec(original, {"root_stem": True}),
        method,
        *options,
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    canvas = execute_spec(spec)[0]
    direct, axes, _ = original.draw(**{k: adapt(v, k) for k, v in spec["draw"].items()})
    direct.style["background-color"] = "white"
    if selection == "nodes":
        mask = np.zeros(
            original.ntips if method.startswith("tip-") else original.nnodes, dtype=bool
        )
        mask[0] = True
    elif selection == "none":
        mask = (False, False, False)
    elif selection == "all":
        mask = (
            True,
            True,
            method not in {"edges", "edge-markers", "edge-labels", "edge-pies"},
        )
    else:
        mask = tuple(selection == key for key in ("tips", "internal", "root"))
    kwargs = {
        k: adapt(v, k)
        for k, v in spec["layers"][0]["arguments"].items()
        if k != "selection"
    }
    getattr(toytree.annotate, ANNOTATIONS[method]["function"])(
        original, axes, mask=mask, **kwargs
    )
    from toytree.drawing.src.axes.lifecycle import (
        invalidate_cartesian_fit_cache,
        stabilize_cartesian_fit,
    )

    invalidate_cartesian_fit_cache(axes)
    stabilize_cartesian_fit(axes)
    assert normalized(direct) == normalized(canvas)


def test_names_arrays_offsets_and_aliases(monkeypatch, capsys):
    """Preserve names and explicit arrays while adapting scalar offsets correctly."""
    original = toytree.tree("(true:1,null:2);")
    spec = add(
        make_spec(original, {}),
        "tip-markers",
        "-n",
        "true",
        "null",
        "-s",
        "10",
        "-c",
        "red",
        "-id",
        "points",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert spec["layers"][0]["arguments"]["selection"] == {"nodes": ["true", "null"]}
    assert execute_spec(spec)[3]["points"] is not None
    spec = add(
        spec,
        "tip-bars",
        "-of",
        "5",
        "-d",
        "dist",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert spec["layers"][-1]["arguments"]["offset"] == 5
    execute_spec(spec)
    spec = add(
        spec,
        "tree-scale",
        "--trim",
        "0",
        "-lb",
        "123",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert spec["layers"][-1]["arguments"]["trim"] == "0"
    assert spec["layers"][-1]["arguments"]["label"] == "123"
    spec = add(
        spec, "node-labels", "-l", '["only"]', monkeypatch=monkeypatch, capsys=capsys
    )
    assert spec["layers"][-1]["arguments"]["labels"] == ["only"]


@pytest.mark.parametrize("method", ANNOTATIONS)
def test_all_help_examples_execute(method, tmp_path, monkeypatch):
    """Execute every displayed command and pipeline through graphic export."""
    monkeypatch.chdir(tmp_path)
    original = tree()
    Path("TRE.nwk").write_text(original.write(include_metadata=True))
    for line in METHODS[method].epilog.splitlines():
        if not line.startswith("$ "):
            continue
        payload = b""
        for stage in line[2:].split(" | "):
            tokens = shlex.split(stage)
            with io.TextIOWrapper(io.BytesIO(payload)) as source:
                with io.TextIOWrapper(io.BytesIO()) as sink:
                    with monkeypatch.context() as patch:
                        patch.setattr(sys, "stdin", source)
                        patch.setattr(sys, "stdout", sink)
                        assert main(shlex.join(tokens[1:])) == 0, stage
                        sink.flush()
                        payload = sink.buffer.getvalue()
    assert Path("figure.svg").read_text().startswith("<svg")
    assert (
        json.loads(Path("annotated.json").read_text())["layers"][-1]["method"] == method
    )


def test_invalid_layer_preserves_destination(tmp_path, monkeypatch, capsys):
    """Keep saved specifications intact after a failed in-place append."""
    destination = tmp_path / "figure.json"
    spec = make_spec(tree(), {})
    destination.write_text(json.dumps(spec))
    before = destination.read_bytes()
    # Updating a saved specification in place is safe after complete validation.
    with pytest.raises(ValueError, match="earlier layer"):
        run_annotate(
            PARSER.parse_args(
                [
                    "annotate",
                    "legend",
                    "-src",
                    "missing",
                    "-i",
                    str(destination),
                    "-o",
                    str(destination),
                ]
            )
        )
    assert destination.read_bytes() == before
    assert capsys.readouterr().out == ""
    assert list(tmp_path.iterdir()) == [destination]


@pytest.mark.parametrize(
    "method,key,value",
    [
        ("node-markers", "size", -1),
        ("node-markers", "opacity", [0, 2]),
        ("tip-bars", "width", 2),
        ("legend", "position", [1]),
        ("color-scale", "orientation", "diagonal"),
        ("tree-scale", "scale", 0),
    ],
)
def test_saved_specs_share_numeric_and_shape_contracts(method, key, value):
    """Enforce the same contracts for saved instructions and CLI options."""
    with pytest.raises(ValueError):
        check({key: value}, annotation_schema(method))
