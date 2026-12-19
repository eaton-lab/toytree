"""Drawing help readability and early argument validation."""

import re

import pytest

from toytree.cli._figure_registry import check, draw_schema
from toytree.cli.cli_draw import run_draw
from toytree.cli.cli_figure import draw_arguments
from toytree.cli.subparsers import get_parser_draw


def test_draw_help_has_lowercase_hints_and_aligned_single_line_options():
    """Keep descriptions readable without uppercase auto-generated metavars."""
    parser = get_parser_draw()
    for action in parser._actions:
        if action.nargs != 0:
            assert action.metavar is not None
            assert action.metavar == action.metavar.lower()
    help_text = parser.format_help()
    for group in ("Input / Output", "Layout / Canvas", "Nodes", "Edges", "Tip Labels"):
        assert group + ":" in help_text
    options = help_text.split("Examples\n", 1)[0]
    rows = [line for line in options.splitlines() if line.startswith("  -")]
    positions = []
    for line in rows:
        match = re.search(r"\S  +(\S)", line)
        assert match, line
        positions.append(match.start(1))
        assert len(line) <= 120
    assert len(set(positions)) == 1
    assert positions[0] <= 48
    assert not any(line.startswith("    ") for line in options.splitlines())
    assert "--spec | toytree annotate" in help_text
    assert "-ec rate -ecm BlueRed" in help_text


@pytest.mark.parametrize(
    ("flag", "value"),
    [
        ("--width", "0"),
        ("--width", "-1"),
        ("--width", "1.5"),
        ("--height", "0"),
        ("--height", "-10"),
        ("--padding", "-1"),
        ("--padding", "nan"),
        ("--padding", "inf"),
        ("--node-sizes", "-1"),
        ("--node-sizes", "nan"),
        ("--edge-widths", "-1"),
        ("--edge-widths", "inf"),
        ("--tip-labels-angles", "nan"),
        ("--tip-labels-angles", "inf"),
        ("--scale-bar", "0"),
        ("--scale-bar", "-1"),
        ("--scale-bar", "nan"),
        ("--scale-bar", "inf"),
        ("--tree-style", "bogus"),
    ],
)
def test_draw_rejects_invalid_numbers_and_presets(flag, value, capsys):
    """Fail during argument parsing, before input or output is accessed."""
    with pytest.raises(SystemExit) as error:
        get_parser_draw().parse_args(["--spec", flag, value])
    assert error.value.code == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert flag in captured.err
    assert "Traceback" not in captured.err


def test_draw_valid_boundaries_and_bare_labels():
    """Retain zero sizes, negative angles, feature mappings, and Boolean scales."""
    args = get_parser_draw().parse_args(
        [
            "--width",
            "1",
            "--height",
            "1",
            "--padding",
            "0",
            "--node-sizes",
            "0",
            "2",
            "--edge-widths",
            "rate",
            "--tip-labels-angles",
            "-45",
            "90",
            "--scale-bar",
            "false",
            "--node-labels",
            "--edge-labels",
            "--tree-style",
            "D",
        ]
    )
    values = draw_arguments(args)
    assert values["node_sizes"] == [0, 2]
    assert values["edge_widths"] == "rate"
    assert values["padding"] == 0
    assert values["tip_labels_angles"] == [-45, 90]
    assert values["scale_bar"] is False
    assert values["node_labels"] is True
    assert values["edge_labels"] is True
    assert values["tree_style"] == "d"


@pytest.mark.parametrize(
    "options",
    [
        ["--open", "-o", "-"],
        ["--spec", "--node-labels-style", "broken"],
        ["--spec", "--node-labels-format", "{:.2f}"],
        ["--spec", "--edge-colormap", "BlueRed"],
    ],
)
def test_draw_rejects_invalid_combinations_before_reading_tree(options, monkeypatch):
    """Bad output/format/style combinations must not wait for piped input."""

    def unexpected(*args, **kwargs):
        pytest.fail("input must not be read for invalid arguments")

    monkeypatch.setattr("toytree.cli._tree_transport.read_tree_auto", unexpected)
    monkeypatch.setattr("toytree.cli._tree_transport.resolve_input_arg", unexpected)
    args = get_parser_draw().parse_args(options)
    with pytest.raises(ValueError):
        run_draw(args)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("width", 0),
        ("height", -1),
        ("padding", -1),
        ("scale_bar", 0),
        ("scale_bar", -1),
        ("scale_bar", float("nan")),
    ],
)
def test_draw_schema_enforces_numeric_bounds(key, value):
    """Specification replay uses the same dimension and scale constraints."""
    with pytest.raises(ValueError):
        check({key: value}, draw_schema())
    check({"width": 1, "height": 1, "padding": 0, "scale_bar": False}, draw_schema())
    check({"width": None, "height": None, "scale_bar": 0.01}, draw_schema())


def test_invalid_spec_destination_is_unchanged(tmp_path, capsys):
    """Validate nonfinite style values before publishing a specification."""
    target = tmp_path / "figure.json"
    target.write_text("existing")
    args = get_parser_draw().parse_args(
        [
            "-i",
            "(a,b);",
            "--spec",
            "-o",
            str(target),
            "--node-style",
            "stroke-width=NaN",
        ]
    )
    with pytest.raises(ValueError):
        run_draw(args)
    assert target.read_text() == "existing"
    assert capsys.readouterr().out == ""


def test_draw_help_examples_execute(tmp_path, monkeypatch):
    """Execute every help example, including stdout and annotation pipelines."""
    import io
    import shlex
    import sys
    from pathlib import Path

    import toytree
    from toytree.cli.main import main

    monkeypatch.chdir(tmp_path)
    tree = toytree.tree("((a:1,b:1)95:1,c:2)100;")
    tree = tree.set_node_data(
        "rate", {node.idx: 0.01 * (node.idx + 1) for node in tree}
    )
    tree.write("TRE.nwk", features=["rate"], include_metadata=True)
    opened = []
    monkeypatch.setattr(
        "toytree.cli.cli_draw.open_with_default_viewer",
        lambda path: opened.append(path) or True,
    )
    examples = [
        line[2:]
        for line in get_parser_draw().format_help().splitlines()
        if line.startswith("$ ")
    ]
    for example in examples:
        payload = b""
        for stage in example.split(" | "):
            tokens = shlex.split(stage)
            output = None
            if ">" in tokens:
                split = tokens.index(">")
                output = Path(tokens[split + 1])
                tokens = tokens[:split]
            with io.TextIOWrapper(io.BytesIO(payload)) as source:
                with io.TextIOWrapper(io.BytesIO()) as sink:
                    monkeypatch.setattr(sys, "stdin", source)
                    monkeypatch.setattr(sys, "stdout", sink)
                    assert main(shlex.join(tokens[1:])) == 0
                    sink.flush()
                    payload = sink.buffer.getvalue()
            if output:
                output.write_bytes(payload)
    assert len(opened) == 1
    assert Path(opened[0]).read_bytes().startswith(b"%PDF")
    for name in ("tree", "circle", "nodes", "support", "rates", "annotated"):
        assert "<svg" in Path(name + ".svg").read_text()


def test_draw_short_aliases_preserve_neighboring_flags():
    """Short forms coexist with -nm/-ta/-e/-E and produce identical specs."""
    import toytree
    from toytree.cli.cli_figure import make_spec
    from toytree.cli.main import setup_parsers

    pairs = [
        ("-ncm", "--node-colormap", ["BlueRed"]),
        ("-nmk", "--node-markers", ["s"]),
        ("-nh", "--node-hover", []),
        ("-nlf", "--node-labels-format", ["{:.0f}"]),
        ("-ecm", "--edge-colormap", ["BlueRed"]),
        ("-el", "--edge-labels", ["support"]),
        ("-elf", "--edge-labels-format", ["{:.0f}"]),
        ("-EL", "--edge-labels-style", ["fill=red", "font-size=11"]),
        ("-em", "--edge-mask", ["1,1,0"]),
        ("-EA", "--edge-align-style", ["stroke=gray"]),
        ("-tcm", "--tip-labels-colormap", ["BlueRed"]),
        ("-tla", "--tip-labels-angles", ["-45"]),
        ("-tlf", "--tip-labels-format", ["{:.1f}"]),
    ]
    common = [
        "draw",
        "--spec",
        "-e",
        "-E",
        "stroke-width=2",
        "-nm",
        "false",
        "-ta",
        "true",
        "-nl",
        "idx",
        "-tl",
        "dist",
        "-nc",
        "dist",
        "-ec",
        "dist",
        "-tc",
        "dist",
    ]
    parser = setup_parsers()
    short_args = common + [
        item for short, _, values in pairs for item in [short, *values]
    ]
    long_args = common + [item for _, long, values in pairs for item in [long, *values]]
    short = parser.parse_args(short_args)
    long = parser.parse_args(long_args)
    assert vars(short) == vars(long)
    assert short.ladderize is True
    assert short.node_mask is False
    assert short.tip_labels_align is True
    assert short.node_hover is True
    assert short.tip_labels_angles == [-45]
    tree = toytree.tree("((a:1,b:1)95:1,c:2)100;")
    assert make_spec(tree, draw_arguments(short)) == make_spec(
        tree, draw_arguments(long)
    )
    # Optional Boolean flags also work without their feature argument.
    assert parser.parse_args(["draw", "-el"]).edge_labels is True
    assert parser.parse_args(["draw", "-nh", "false"]).node_hover is False


def test_every_draw_annotation_option_has_a_short_alias():
    """All options in the three annotation groups expose a concise alias."""
    parser = get_parser_draw()
    for group in parser._action_groups:
        if group.title not in {"Nodes", "Edges", "Tip Labels"}:
            continue
        for action in group._group_actions:
            assert any(
                flag.startswith("-") and not flag.startswith("--")
                for flag in action.option_strings
            ), action.dest
