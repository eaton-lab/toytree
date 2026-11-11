"""Public figure CLI pipelines, registry contracts, rendering, and failure atomicity."""

import inspect
import io
import json
import re
import subprocess
import sys
from copy import deepcopy

import numpy as np
import pytest
import toyplot.svg
from conftest import metadata_bytes

import toytree
from toytree.cli._figure_registry import ANNOTATIONS, annotation_schema, check
from toytree.cli.cli_draw import run_draw
from toytree.cli.cli_figure import (
    execute_spec,
    make_spec,
    run_annotate,
    run_render,
    validate_spec,
)
from toytree.cli.main import main, setup_parsers


def tree():
    """Build a tree fixture with categorical and numeric features."""
    result = toytree.tree("((a:1,b:1)90:1,c:2)Root:0.3;", internal_labels="name")
    result[-2].support = 90.0
    result = result.set_node_data(
        "group",
        {0: "wet", 1: "dry", 2: "wet"},
        default="dry",
        metadata={"state_labels": ("wet", "dry")},
    )
    result = result.set_node_data(
        "prob",
        {n.idx: (0.25, 0.75, 0.0) for n in result},
        metadata={"type": "probabilities", "state_labels": ("Z", "A", "M")},
    )
    return result.set_node_data("rate", {i: float(i + 1) for i in range(result.nnodes)})


def method_options(method):
    """Supply required inputs without changing each method's API defaults."""
    if method in {"node-pies", "edge-pies"}:
        return ["--data", "prob"]
    if method == "node-bars":
        return ["--bar-min", "0", "--bar-max", "height"]
    return ["--data", "rate"] if method == "tip-bars" else []


def add(spec, method, *options, monkeypatch, capsys):
    """Append a layer through the public CLI parser."""
    monkeypatch.setattr(sys, "stdin", io.StringIO(json.dumps(spec)))
    args = setup_parsers().parse_args(["annotate", method, *options])
    run_annotate(args)
    return json.loads(capsys.readouterr().out)


def normalized(canvas):
    """Normalize random Toyplot identifiers for SVG comparisons."""
    import xml.etree.ElementTree as ET

    element = toyplot.svg.render(canvas)
    text = ET.tostring(element, encoding="unicode")
    # Toyplot creates random identifiers; compare every other SVG attribute.
    return re.sub(r"t[0-9a-f]{32}", "ID", text)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d", "c", "un"])
def test_roundtrip_matches_direct_python_geometry(layout):
    """Check roundtrip matches direct python geometry."""
    original = tree()
    kwargs = dict(
        layout=layout,
        root_stem=False,
        node_labels="name",
        edge_labels=("support", "{:.0f}"),
    )
    direct, _, _ = original.draw(**kwargs)
    direct.style["background-color"] = "white"
    spec = make_spec(
        original,
        dict(
            layout=layout,
            root_stem=False,
            node_labels="name",
            edge_labels={"feature": "support", "format": "{:.0f}"},
        ),
    )
    replay, _, mark, _ = execute_spec(spec)
    np.testing.assert_allclose(mark.ntable, original.draw(**kwargs)[2].ntable)
    assert normalized(replay) == normalized(direct)


@pytest.mark.parametrize("preset", list("nspocdbur"))
def test_all_style_presets_snapshot(preset):
    """Check all style presets snapshot."""
    spec = make_spec(tree(), {"tree_style": preset})
    execute_spec(spec)
    assert spec["draw"]["tree_style"] is None


@pytest.mark.parametrize(
    "method", [m for m, e in ANNOTATIONS.items() if not e["source"]]
)
def test_each_layer_executes(method, monkeypatch, capsys):
    """Check each layer executes."""
    spec = make_spec(tree(), {})
    options = method_options(method)
    amended = add(spec, method, *options, monkeypatch=monkeypatch, capsys=capsys)
    assert amended["tree"] == spec["tree"]
    assert amended["layers"][0]["id"] == "layer-1"
    _, _, _, marks = execute_spec(amended)
    assert marks["layer-1"] is not None


@pytest.mark.parametrize(
    "method,source,options",
    [
        ("legend", "tip-tiles", ["--color-feature", "group", "--cmap", "Set2"]),
        ("color-scale", "tip-tiles", ["--color-feature", "rate", "--cmap", "BlueRed"]),
        ("mark-scale", "tip-bars", ["--data", "rate"]),
    ],
)
def test_source_layers_and_keys(method, source, options, monkeypatch, capsys):
    """Check source layers and keys."""
    spec = make_spec(tree(), {})
    spec = add(
        spec, source, *options, "--id", "data", monkeypatch=monkeypatch, capsys=capsys
    )
    spec = add(spec, method, "--source", "data", monkeypatch=monkeypatch, capsys=capsys)
    assert execute_spec(spec)[3]["layer-2"] is not None


def test_annotation_matches_python_and_bounds(monkeypatch, capsys):
    """Check annotation matches python and bounds."""
    original = tree()
    spec = make_spec(original, {"width": 650, "height": 400})
    spec = add(
        spec,
        "tip-tiles",
        "--color-feature",
        "group",
        "--cmap",
        "Set2",
        "--id",
        "groups",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    spec = add(
        spec,
        "legend",
        "--source",
        "groups",
        "--label-style",
        "font-size=24",
        "--offset",
        "80",
        "20",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    canvas, axes, _, _ = execute_spec(spec)
    c, a, _ = original.draw(width=650, height=400)
    c.style["background-color"] = "white"
    tiles = original.annotate.add_tip_tiles(a, color=("group", "Set2"))
    original.annotate.add_legend_from_annotation_marker(
        a, tiles, label_style={"font-size": 24}, offset=[80, 20]
    )
    from toytree.drawing.src.axes.lifecycle import (
        invalidate_cartesian_fit_cache,
        stabilize_cartesian_fit,
    )

    invalidate_cartesian_fit_cache(a)
    stabilize_cartesian_fit(a)
    assert normalized(c) == normalized(canvas)


def test_selection_and_formatting(monkeypatch, capsys):
    """Check selection and formatting."""
    spec = make_spec(tree(), {})
    spec = add(
        spec,
        "edge-labels",
        "--labels",
        "rate",
        "--labels-format",
        "{:.2f}",
        "--nodes",
        "0",
        "--id",
        "one",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    spec = add(
        spec, "node-markers", "--show", "none", monkeypatch=monkeypatch, capsys=capsys
    )
    _, _, _, marks = execute_spec(spec)
    assert marks["one"] is not None
    assert marks["layer-2"] is None


@pytest.mark.parametrize("flag", ["--ascii", "-a", "--view", "-v"])
def test_removed_flags_are_errors(flag):
    """Check removed flags are errors."""
    with pytest.raises(SystemExit) as error:
        setup_parsers().parse_args(["draw", flag])
    assert error.value.code == 2


@pytest.mark.parametrize(
    "command",
    [
        "draw --schema",
        "render --schema",
        "annotate --list --json",
        "annotate tip-tiles --schema",
        "annotate tip-tiles --help",
    ],
)
def test_discovery_is_lazy(command):
    """Check discovery is lazy."""
    code = (
        "import sys; from toytree.cli.main import main;\n"
        f"try: main({command!r})\n"
        "except SystemExit: pass\n"
        "assert not any(x.startswith(('toyplot','numpy','pandas','toytree.core')) "
        "for x in sys.modules)"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("method", list(ANNOTATIONS))
def test_registry_defaults_match_api(method):
    """Check registry defaults match api."""
    entry = ANNOTATIONS[method]
    fn = (
        toytree.annotate.add_legend
        if method == "legend"
        else getattr(toytree.annotate, entry["function"])
    )
    sig = inspect.signature(fn)
    for name, field in entry["parameters"].items():
        if name in sig.parameters:
            if field.get("required"):
                assert sig.parameters[name].default is inspect.Parameter.empty
            else:
                assert field["default"] == sig.parameters[name].default
    values = {
        k: deepcopy(v["default"])
        for k, v in entry["parameters"].items()
        if not v.get("required")
    }
    for key, field in entry["parameters"].items():
        if field.get("required"):
            with pytest.raises(ValueError, match="missing"):
                check(values, annotation_schema(method))
    required = {"data": "prob", "bar_min": 0, "bar_max": "height"}
    values.update(
        {k: required[k] for k, v in entry["parameters"].items() if v.get("required")}
    )
    check(json.loads(json.dumps(values)), annotation_schema(method))


def test_output_modes_and_atomic_failure(tmp_path, monkeypatch, capsys):
    """Check output modes and atomic failure."""
    parser = setup_parsers()
    jsonpath = tmp_path / "figure.custom"
    run_draw(parser.parse_args(["draw", "-i", "(a,b);", "--spec", "-o", str(jsonpath)]))
    args = parser.parse_args(
        ["render", "-i", str(jsonpath), "-o", str(tmp_path / "figure.svg")]
    )
    run_render(args)
    assert (tmp_path / "figure.svg").read_text().startswith("<svg")
    run_render(
        parser.parse_args(
            [
                "render",
                "-i",
                str(jsonpath),
                "-o",
                str(tmp_path / "figure.pdf"),
                "-f",
                "svg",
            ]
        )
    )
    assert not (tmp_path / "figure.pdf").exists()
    opened = []
    monkeypatch.setattr(
        "toytree.cli.cli_draw.open_with_default_viewer",
        lambda path: opened.append(path) or True,
    )
    run_render(
        parser.parse_args(
            ["render", "-i", str(jsonpath), "-o", str(tmp_path / "open.svg"), "--open"]
        )
    )
    assert opened == [str(tmp_path / "open.svg")]
    invalid = json.loads(jsonpath.read_text())
    invalid["draw"]["node_labels"] = "missing-feature"
    jsonpath.write_text(json.dumps(invalid))
    target = tmp_path / "figure.svg"
    before = target.read_bytes()
    with pytest.raises(Exception):
        run_render(args)
    assert target.read_bytes() == before


def test_graphic_stdout_and_draw_replay_equivalence(tmp_path):
    """Check graphic stdout and draw replay equivalence."""
    prefix = [sys.executable, "-m", "toytree.cli.main"]
    direct = subprocess.run(
        prefix + ["draw", "-i", "(a,b);", "-f", "svg"], capture_output=True
    )
    spec = subprocess.run(
        prefix + ["draw", "-i", "(a,b);", "--spec"], capture_output=True
    )
    replay = subprocess.run(
        prefix + ["render", "-f", "svg"], input=spec.stdout, capture_output=True
    )
    for result in [direct, spec, replay]:
        assert result.returncode == 0, result.stderr

    def norm(text):
        return re.sub(rb"t[0-9a-f]{32}", b"ID", text)

    assert norm(direct.stdout) == norm(replay.stdout)


@pytest.mark.parametrize(
    "mutate",
    [
        lambda s: s.update(schema_version=2),
        lambda s: s["draw"].update(typo=1),
        lambda s: s["layers"].append(dict(id="x", method="unknown", arguments={})),
        lambda s: s["layers"].append(
            dict(id="x", method="legend", arguments={}, source="future")
        ),
        lambda s: s["layers"].extend(
            [dict(id="x", method="node-labels", arguments={})] * 2
        ),
    ],
)
def test_invalid_specs(mutate):
    """Check invalid specs."""
    spec = make_spec(tree(), {})
    mutate(spec)
    with pytest.raises(ValueError):
        validate_spec(spec)


def test_bare_draw_and_incompatible_modes(capsys):
    """Check bare draw and incompatible modes."""
    for command in [
        "draw -i (a,b);",
        "draw --spec -f svg",
        "draw --spec --open",
        "render --open -o -",
    ]:
        assert main(command) == 1
        assert "Error:" in capsys.readouterr().err


@pytest.mark.parametrize("prefix", ["a", "re"])
def test_new_prefix_ambiguities(prefix):
    """Check new prefix ambiguities."""
    with pytest.raises(SystemExit) as error:
        main(prefix + " --help")
    assert error.value.code == 2


def test_append_does_not_parse_tree(monkeypatch, capsys):
    """An annotation stage preserves tree bytes without constructing a ToyTree."""
    spec = make_spec(tree(), {})

    def unexpected(*args, **kwargs):
        raise AssertionError("annotation stage parsed its tree")

    monkeypatch.setattr(toytree, "tree", unexpected)
    amended = add(
        spec,
        "node-markers",
        "--show",
        "internal",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert amended["tree"] == spec["tree"]


def test_new_draw_flags_snapshot(tmp_path):
    """Expanded flags preserve mappings, masks, formatters, and independent styles."""
    from toytree.cli.cli_figure import draw_arguments

    args = setup_parsers().parse_args(
        [
            "draw",
            "--node-labels",
            "name",
            "--edge-labels",
            "support",
            "--edge-labels-format",
            "{:.1f}",
            "--edge-mask",
            "1,1,0",
            "--edge-labels-style",
            "fill=red",
            "font-size=11",
            "--node-labels-style",
            "fill=blue",
            "--node-sizes",
            "rate",
            "--edge-widths",
            "rate",
            "--node-markers",
            "s",
            "--node-colors",
            "group",
            "--node-colormap",
            "Set2",
            "--tip-labels",
            "group",
            "--tip-labels-angles",
            "15",
            "--root-stem",
            "false",
            "--node-hover",
            "true",
            "--label",
            "Example",
            "--scale-bar",
            "2",
        ]
    )
    spec = make_spec(tree(), draw_arguments(args))
    assert spec["draw"]["node_labels_style"]["fill"] == "blue"
    assert spec["draw"]["edge_labels_style"]["fill"] == "red"
    assert spec["draw"]["edge_mask"] == {"groups": [True, True, False]}
    assert spec["draw"]["node_colors"] == {"feature": "group", "cmap": "Set2"}
    execute_spec(spec)


@pytest.mark.parametrize("method", ["legend", "color-scale", "mark-scale"])
def test_empty_and_incompatible_sources(method, monkeypatch, capsys):
    """Source-based keys reject invisible and incompatible annotation marks."""
    spec = make_spec(tree(), {})
    spec = add(
        spec,
        "node-markers",
        "--show",
        "none",
        "--id",
        "hidden",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    spec = add(
        spec, method, "--source", "hidden", monkeypatch=monkeypatch, capsys=capsys
    )
    with pytest.raises(ValueError, match="no visible mark"):
        execute_spec(spec)
    spec["layers"][0]["arguments"]["selection"] = {"show": "all"}
    with pytest.raises(ValueError, match="Layer"):
        execute_spec(spec)


def test_io_metadata_cli_roundtrip(tmp_path):
    """Tree export through CLI and figure embedding retain sparse typed values."""
    original = tree()
    original[0].nested = {"x": [True, None, 2**70], "y": (0.1, "001")}
    source = tmp_path / "tree.nwk"
    source.write_bytes(metadata_bytes(original))
    output = tmp_path / "tree.nwk"
    assert main(f"io -i {source} -o {output} --include-metadata") == 0
    restored = toytree.tree(output)
    assert restored[0].nested == original[0].nested
    assert restored.feature_metadata == original.feature_metadata
    assert restored[-1].dist == original[-1].dist
    spec = make_spec(original, {})
    assert toytree.tree(spec["tree"])[0].nested == original[0].nested


def test_render_and_failed_annotation_preserve_spec(tmp_path, monkeypatch, capsys):
    """Render a graphic and leave the source intact after failed annotation."""
    spec = make_spec(tree(), {})
    path = tmp_path / "figure.json"
    path.write_text(json.dumps(spec))
    original = path.read_bytes()
    target = tmp_path / "figure.svg"
    assert main(f"render -i {path} -o {target}") == 0
    assert target.read_bytes().startswith(b"<svg")
    assert path.read_bytes() == original
    assert capsys.readouterr().out == ""
    assert main(f"annotate legend -i {path} -o {path} --source future") == 1
    assert path.read_bytes() == original


def test_render_default_pdf_and_explicit_stdout():
    """PDF remains the fallback and an explicit stdout path accepts SVG."""
    prefix = [sys.executable, "-m", "toytree.cli.main"]
    spec = json.dumps(make_spec(tree(), {})).encode()
    for options, signature in [([], b"%PDF"), (["-o", "-", "-f", "svg"], b"<svg")]:
        result = subprocess.run(
            prefix + ["render", *options], input=spec, capture_output=True
        )
        assert result.returncode == 0, result.stderr
        assert result.stdout.startswith(signature)
