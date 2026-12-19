"""Shared selector, publication, and saved-specification validation contracts."""

import json
import stat

import numpy as np
import pytest
from test_figure_pipeline import add, method_options, normalized, tree

import toytree
from toytree.cli import cli_figure
from toytree.cli._figure_registry import ANNOTATIONS, annotation_schema
from toytree.cli.cli_draw import run_draw
from toytree.cli.main import setup_parsers


@pytest.mark.parametrize(
    "method", [m for m, e in ANNOTATIONS.items() if e["selection"]]
)
def test_explicit_selectors_match_index_geometry(method, monkeypatch, capsys):
    """Every selectable method renders shared queries like their resolved indices."""
    original = tree()
    original[0].name = "001"
    original[1].name = "001"
    spec = cli_figure.make_spec(original, {"root_stem": True})
    options = method_options(method)
    selected = add(
        spec,
        method,
        *options,
        "--nodes",
        "name:001",
        "idx:0",
        "~^001$",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    indexed = add(
        spec,
        method,
        *options,
        "--nodes",
        "0",
        "1",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert selected["tree"] == spec["tree"]
    assert normalized(cli_figure.execute_spec(selected)[0]) == normalized(
        cli_figure.execute_spec(indexed)[0]
    )


def test_union_order_negative_index_and_empty_name():
    """Overlapping queries preserve ordering and distinguish empty/numeric names."""
    original = toytree.tree("((a:1,b:1):1,c:2);")
    original[0].name = "0"
    original[1].name = "0"
    mask = cli_figure._selection(
        original, {"nodes": ["idx:-1", "name:0", 0]}, "node-markers"
    )
    assert np.flatnonzero(mask).tolist() == [0, 1, original.nnodes - 1]
    assert not cli_figure._selection(
        original, {"nodes": ["idx:-1"]}, "tip-markers"
    ).any()
    mask = cli_figure._selection(original, {"nodes": ["name:"]}, "node-markers")
    assert np.flatnonzero(mask).tolist() == [3, 4]


@pytest.mark.parametrize("query", ["idx:", "idx:1.5", "idx:abc", "~[", ""])
def test_selector_syntax_rejected_before_input(query, monkeypatch):
    """Malformed selectors must not consume a pipeline."""

    def unexpected(*args):
        pytest.fail("must not read input")

    monkeypatch.setattr(cli_figure, "read_spec", unexpected)
    args = setup_parsers().parse_args(["annotate", "node-markers", "--nodes", query])
    with pytest.raises(ValueError):
        cli_figure.run_annotate(args)


def test_unmatched_selection_is_deferred_and_identifies_layer(monkeypatch, capsys):
    """Appending stays tree independent while render reports the failing layer."""
    spec = cli_figure.make_spec(tree(), {})
    spec = add(
        spec,
        "node-markers",
        "--nodes",
        "name:absent",
        "--id",
        "highlight",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert spec["layers"][0]["arguments"]["selection"] == {"nodes": ["name:absent"]}
    with pytest.raises(
        ValueError, match=r"Layer highlight \(node-markers\).*No nodes match"
    ):
        cli_figure.execute_spec(spec)


@pytest.mark.parametrize(
    "style",
    [
        ["stroke-width=1", "stroke_width=2"],
        ["fill=red", "fill=blue"],
        ["fill="],
        ["opacity=NaN"],
        ["=red"],
        ["fill"],
    ],
)
def test_draw_style_rejected_before_tree_read(style, monkeypatch):
    """Drawing and annotation flags reject the same malformed styles early."""

    def unexpected(*args, **kwargs):
        pytest.fail("must not read input")

    monkeypatch.setattr("toytree.cli._tree_transport.read_tree_auto", unexpected)
    args = setup_parsers().parse_args(["draw", "--spec", "--edge-style", *style])
    with pytest.raises(ValueError):
        run_draw(args)


@pytest.mark.parametrize("location", ["draw", "annotation"])
@pytest.mark.parametrize(
    "style", [{"fill": " "}, {"": "red"}, {"stroke_width": 1, "stroke-width": 2}]
)
def test_saved_specification_cannot_bypass_style_checks(location, style):
    """JSON input obeys the same normalized CSS key rules as flags."""
    spec = cli_figure.make_spec(tree(), {})
    if location == "draw":
        spec["draw"]["edge_style"] = style
    else:
        spec["layers"] = [
            {"id": "a", "method": "node-markers", "arguments": {"style": style}}
        ]
    with pytest.raises(ValueError, match="CSS"):
        cli_figure.validate_spec(spec)


def test_saved_specification_checks_selector_and_limits():
    """Validate saved selector syntax and scale bounds before rendering."""
    spec = cli_figure.make_spec(tree(), {})
    spec["layers"] = [
        {
            "id": "a",
            "method": "node-markers",
            "arguments": {"selection": {"nodes": ["idx:oops"]}},
        }
    ]
    with pytest.raises(ValueError, match="index selector"):
        cli_figure.validate_spec(spec)
    from toytree.cli._figure_registry import validate_annotation_arguments

    with pytest.raises(ValueError, match="increasing"):
        validate_annotation_arguments("color-scale", {"limits": [3, 1]})


@pytest.mark.parametrize("operation", ["annotate", "draw", "render"])
def test_existing_output_permissions_preserved(operation, tmp_path):
    """Specifications and graphics retain destination mode during replacement."""
    path = tmp_path / ("figure.svg" if operation == "render" else "figure.json")
    spec = cli_figure.make_spec(tree(), {})
    path.write_text(json.dumps(spec))
    path.chmod(0o640)
    parser = setup_parsers()
    if operation == "annotate":
        cli_figure.run_annotate(
            parser.parse_args(
                ["annotate", "node-markers", "-i", str(path), "-o", str(path)]
            )
        )
        assert json.loads(path.read_text())["tree"] == spec["tree"]
    elif operation == "draw":
        run_draw(
            parser.parse_args(["draw", "-i", "(a:1,b:1);", "--spec", "-o", str(path)])
        )
    else:
        source = tmp_path / "source.json"
        source.write_text(json.dumps(spec))
        cli_figure.run_render(
            parser.parse_args(["render", "-i", str(source), "-o", str(path)])
        )
    assert stat.S_IMODE(path.stat().st_mode) == 0o640


def test_annotation_publication_failure_preserves_same_path(
    tmp_path, monkeypatch, capsys
):
    """A failed same-path edit leaves input bytes intact and no staging files."""
    path = tmp_path / "figure.json"
    path.write_text(json.dumps(cli_figure.make_spec(tree(), {})))
    before = path.read_bytes()

    def fail(*args):
        raise OSError("replacement failed")

    monkeypatch.setattr("toytree.cli._publication.os.replace", fail)
    args = setup_parsers().parse_args(
        ["annotate", "node-markers", "-i", str(path), "-o", str(path)]
    )
    with pytest.raises(OSError, match="replacement failed"):
        cli_figure.run_annotate(args)
    assert path.read_bytes() == before
    assert list(tmp_path.iterdir()) == [path]
    assert capsys.readouterr().out == ""


def test_discovery_is_descriptive_and_preserves_method_list(capsys):
    """Discovery adds capabilities without changing the ordered method list."""
    cli_figure.run_annotate(
        setup_parsers().parse_args(["annotate", "--list", "--json"])
    )
    result = json.loads(capsys.readouterr().out)
    assert result["methods"] == list(ANNOTATIONS)
    for method, entry in ANNOTATIONS.items():
        assert result["details"][method]["description"]
        assert result["details"][method]["details"]
        schema = annotation_schema(method)
        assert schema["title"] == f"toytree annotate {method}"
        assert schema["x-source-required"] == bool(entry["source"])
        if entry["selection"]:
            assert "idx:integer" in schema["properties"]["selection"]["description"]


def test_parser_identities_are_expanded():
    """Shared command names never expose argparse formatting placeholders."""
    parser = setup_parsers()
    for action in parser._actions:
        if action.dest == "subcommand":
            for sub in action.choices.values():
                assert "%(prog)s" not in sub.prog


@pytest.mark.parametrize("kind", ["spec", "graphic"])
def test_draw_destination_rejected_before_input(kind, tmp_path, monkeypatch):
    """Invalid file destinations fail before tree reads in either drawing mode."""

    def unexpected(*args, **kwargs):
        pytest.fail("must not read input")

    monkeypatch.setattr("toytree.cli._tree_transport.read_tree_auto", unexpected)
    options = ["--spec"] if kind == "spec" else []
    args = setup_parsers().parse_args(
        ["draw", *options, "-o", str(tmp_path / "absent" / "figure.svg")]
    )
    with pytest.raises(ValueError, match="directory does not exist"):
        run_draw(args)


def test_spec_serialization_failure_leaves_files_and_stdout_untouched(tmp_path, capsys):
    """Complete serialization precedes either file replacement or stdout output."""
    path = tmp_path / "figure.json"
    path.write_bytes(b"existing")
    spec = cli_figure.make_spec(tree(), {})
    spec["draw"]["node_style"]["opacity"] = float("nan")
    for output in (path, "-"):
        with pytest.raises(ValueError):
            cli_figure.write_spec(spec, output)
    assert path.read_bytes() == b"existing"
    assert list(tmp_path.iterdir()) == [path]
    assert capsys.readouterr().out == ""
