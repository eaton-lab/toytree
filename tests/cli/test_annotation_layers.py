"""Pie, interval, and tip-path layers preserve public annotation semantics."""

import io
import json
import shlex
import subprocess
import sys

import numpy as np
import pytest
from test_figure_pipeline import add, normalized, tree

import toytree
from toytree.cli.cli_figure import (
    adapt,
    execute_spec,
    make_spec,
    run_annotate,
    validate_spec,
)
from toytree.cli.main import main, setup_parsers
from toytree.drawing.src.axes.lifecycle import (
    invalidate_cartesian_fit_cache,
    stabilize_cartesian_fit,
)

PARSER = setup_parsers()
NEW_METHODS = ("node-pies", "edge-pies", "node-bars", "tip-paths")


def test_missing_arguments_and_conflicts_precede_input(monkeypatch, capsys):
    """Missing data and malformed controls must not consume an incoming pipe."""

    def unread(*args):
        pytest.fail("unexpected input read")

    monkeypatch.setattr("toytree.cli.cli_figure.read_spec", unread)
    commands = [
        "node-pies",
        "edge-pies",
        "node-bars --bar-min 0",
        "node-pies -d prob -c red blue -cm Set2",
        "node-pies -d prob -ow -1",
        "edge-pies -d prob -iw -1",
        "node-bars -min 3 -max 2",
        "node-bars -min 0 2 -max 1 1",
        "tip-paths -bf 0.8 0.2",
        "tip-paths -bf -0.1 1",
        "tip-paths -bf 0 0.5 1",
    ]
    for command in commands:
        with pytest.raises(ValueError):
            run_annotate(PARSER.parse_args(["annotate", *shlex.split(command)]))
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("method", NEW_METHODS)
def test_new_discovery_remains_lazy(method):
    """Help and schemas must remain independent of scientific imports."""
    for flag in ("--help", "--schema"):
        script = f"""
import sys
from toytree.cli.main import main
try:
    main('annotate {method} {flag}')
except SystemExit as error:
    assert error.code == 0
assert not any(x in sys.modules for x in ('numpy', 'pandas', 'toyplot', 'toytree.core'))
"""
        result = subprocess.run(
            [sys.executable, "-c", script], capture_output=True, text=True
        )
        assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("method", ["node-pies", "edge-pies"])
@pytest.mark.parametrize("layout", ["r", "l", "u", "d", "c", "un"])
def test_pie_roundtrip_geometry_palettes_and_legends(
    method, layout, monkeypatch, capsys
):
    """Compare replay geometry and keys with Python after metadata snapshotting."""
    original = tree()
    spec = make_spec(original, {"layout": layout, "root_stem": True, "edge_type": "b"})
    spec = add(
        spec,
        method,
        "-d",
        "prob",
        "-s",
        "38",
        "-cm",
        "Set2",
        "-x",
        "25",
        "-y",
        "-12",
        "-ow",
        "3",
        "-iw",
        "1",
        "-r",
        "30",
        "-id",
        "states",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    spec = add(
        spec,
        "legend",
        "-src",
        "states",
        "--side",
        "right",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    canvas, _, _, marks = execute_spec(spec)
    assert marks["states"]._color_mapping["categories"] == ["Z", "A", "M"]
    np.testing.assert_array_equal(marks["states"].data[:, 2], 0)
    assert len(marks["states"].data) == original.nnodes - (method == "edge-pies")
    direct, axes, _ = original.draw(**{k: adapt(v, k) for k, v in spec["draw"].items()})
    direct.style["background-color"] = "white"
    fn = (
        original.annotate.add_node_pie_markers
        if method == "node-pies"
        else original.annotate.add_edge_pie_markers
    )
    pies = fn(
        axes,
        "prob",
        size=38,
        colors="Set2",
        xshift=25,
        yshift=-12,
        ostroke_width=3.0,
        istroke_width=1.0,
        rotate=30,
    )
    original.annotate.add_legend_from_annotation_marker(axes, pies, side="right")
    invalidate_cartesian_fit_cache(axes)
    stabilize_cartesian_fit(axes)
    assert normalized(canvas) == normalized(direct)


@pytest.mark.parametrize("labels", [(2, 1, 0), ("2", "1", "0")])
def test_component_types_order_and_palette_survive_snapshot(
    labels, monkeypatch, capsys
):
    """Retain typed state order and an explicit category palette, including zeros."""
    original = tree().set_node_data(
        "p",
        {i: (0.2, 0.8, 0) for i in range(5)},
        metadata={"type": "probabilities", "state_labels": labels},
    )
    spec = make_spec(original, {})
    saved = spec["tree"]
    spec = add(
        spec,
        "node-pies",
        "-d",
        "p",
        "-c",
        "red",
        "blue",
        "green",
        "-id",
        "states",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    assert spec["tree"] == saved
    assert toytree.tree(saved).feature_metadata["p"]["state_labels"] == labels
    spec = add(spec, "legend", "-src", "states", monkeypatch=monkeypatch, capsys=capsys)
    marks = execute_spec(spec)[3]
    assert marks["states"]._color_mapping["categories"] == ["2", "1", "0"]
    assert marks["states"].colors[0] == toytree.color.ToyColor("red")


@pytest.mark.parametrize("length", [4, 5])
def test_edge_pie_arrays_and_binary_shorthand(length, monkeypatch, capsys):
    """Ordinary edges accept short/full vectors without suppressing equal rows."""
    spec = add(
        make_spec(tree(), {"root_stem": True}),
        "edge-pies",
        "-d",
        json.dumps([0.3] * length),
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    pies = execute_spec(spec)[3]["layer-1"]
    np.testing.assert_allclose(pies.data, [[0.3, 0.7]] * 4)


def test_missing_unselected_rows_and_explicit_stem(monkeypatch, capsys):
    """A stem needs root data; missing unselected vectors remain permissible."""
    rows = [[None, None]] * 4 + [[0.4, 0.6]]
    spec = add(
        make_spec(tree(), {"root_stem": True}),
        "edge-pies",
        "-d",
        json.dumps(rows),
        "-sh",
        "root",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    pies = execute_spec(spec)[3]["layer-1"]
    np.testing.assert_allclose(pies.data, [[0.4, 0.6]])
    spec["layers"][0]["arguments"]["selection"] = {"show": "all"}
    with pytest.raises(ValueError, match="finite"):
        execute_spec(spec)


@pytest.mark.parametrize(
    "data",
    [
        [[0.1, 0.2]] * 5,
        [[-0.1, 1.1]] * 5,
        [[0.5, 0.5]] * 2,
    ],
)
def test_invalid_probabilities_never_publish_graphics(
    data, tmp_path, monkeypatch, capsys
):
    """Selected invalid rows fail without normalization or destination replacement."""
    spec = add(
        make_spec(tree(), {}),
        "node-pies",
        "-d",
        json.dumps(data),
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    source = tmp_path / "figure.json"
    target = tmp_path / "figure.svg"
    source.write_text(json.dumps(spec))
    target.write_text("keep")
    assert main(shlex.join(["render", "-i", str(source), "-o", str(target)])) == 1
    assert target.read_text() == "keep"
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("method", ["node-bars", "tip-paths"])
@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
def test_interval_and_path_controls_match_python(method, layout, monkeypatch, capsys):
    """Check bounds, coordinate units, curvature, hover data, and layering."""
    original = (
        tree()
        .set_node_data("lower", {n.idx: n.height for n in tree()})
        .set_node_data("upper", {n.idx: n.height + 0.3 for n in tree()})
    )
    spec = make_spec(original, {"layout": layout})
    if method == "node-bars":
        options = [
            "-min",
            "lower",
            "-max",
            "upper",
            "-s",
            "0.3",
            "-op",
            "0.6",
            "-cf",
            "group",
            "-cm",
            "Set2",
            "-x",
            "10",
            "-y",
            "-8",
            "-z",
            "-1",
        ]
        kwargs = dict(
            bar_min="lower",
            bar_max="upper",
            size=0.3,
            opacity=0.6,
            color=("group", "Set2"),
            xshift=10,
            yshift=-8,
            z_index=-1,
        )
        fn = original.annotate.add_node_bars
    else:
        options = [
            "-sp",
            "[2,0,1]",
            "-en",
            "dist",
            "-bf",
            "0.2",
            "0.8",
            "-ost",
            "5",
            "-oen",
            "12",
            "-os",
            "4",
            "--hover",
            "name",
            "-cf",
            "group",
            "-cm",
            "Set2",
            "-S",
            "stroke-width=3",
            "--below",
            "false",
        ]
        kwargs = dict(
            spans=[2, 0, 1],
            ends="dist",
            bezier_fractions=(0.2, 0.8),
            offset_start=5,
            offset_end=12,
            offset_span=4,
            hover="name",
            color=("group", "Set2"),
            style={"stroke-width": 3},
            below=False,
        )
        fn = original.annotate.add_tip_paths
    spec = add(
        spec, method, *options, "-id", "data", monkeypatch=monkeypatch, capsys=capsys
    )
    spec = add(spec, "legend", "-src", "data", monkeypatch=monkeypatch, capsys=capsys)
    canvas = execute_spec(spec)[0]
    direct, axes, _ = original.draw(**{k: adapt(v, k) for k, v in spec["draw"].items()})
    direct.style["background-color"] = "white"
    mark = fn(axes, **kwargs)
    original.annotate.add_legend_from_annotation_marker(axes, mark)
    invalidate_cartesian_fit_cache(axes)
    stabilize_cartesian_fit(axes)
    assert normalized(canvas) == normalized(direct)


@pytest.mark.parametrize(
    "method,options,draw",
    [
        ("node-bars", ["-min", "0", "-max", "height"], {"layout": "c"}),
        ("node-bars", ["-min", "0", "-max", "height"], {"use_edge_lengths": False}),
        ("tip-paths", [], {"layout": "c"}),
        ("tip-paths", [], {"layout": "un"}),
    ],
)
def test_unsupported_layouts_are_layer_errors(
    method, options, draw, monkeypatch, capsys
):
    """Leave API layout restrictions intact with layer-specific diagnostics."""
    spec = add(
        make_spec(tree(), draw),
        method,
        *options,
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    with pytest.raises(ValueError, match=r"Layer layer-1"):
        execute_spec(spec)


def test_saved_instructions_validate_pair_constraints(monkeypatch, capsys):
    """Replay validates the same cross-field constraints as command input."""
    spec = add(
        make_spec(tree(), {}), "tip-paths", monkeypatch=monkeypatch, capsys=capsys
    )
    spec["layers"][0]["arguments"]["bezier_fractions"] = [0.8, 0.2]
    with pytest.raises(ValueError, match="first < second"):
        validate_spec(spec)


def test_ctmc_to_pies_and_legend(tmp_path, monkeypatch, capsys):
    """Exercise reconstruction output and probability metadata through the CLI."""
    original = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);").set_node_data(
        "habitat",
        {"a": "forest", "b": "forest", "c": "grassland", "d": "grassland"},
        metadata={"type": "categorical", "state_labels": ("grassland", "forest")},
    )
    path = tmp_path / "traits.nwk"
    path.write_text(original.write(features=["habitat"], include_metadata=True))
    assert (
        main(
            shlex.join(
                [
                    "anc-state",
                    "ctmc",
                    "-i",
                    str(path),
                    "--feature",
                    "habitat",
                    "--model",
                    "ER",
                    "--nstates",
                    "2",
                ]
            )
        )
        == 0
    )
    inferred = capsys.readouterr().out
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(inferred.encode())))
    assert main("draw --spec") == 0
    spec = json.loads(capsys.readouterr().out)
    spec = add(
        spec,
        "node-pies",
        "-d",
        "habitat_anc_posterior",
        "-cm",
        "Set2",
        "-id",
        "states",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    spec = add(spec, "legend", "-src", "states", monkeypatch=monkeypatch, capsys=capsys)
    marks = execute_spec(spec)[3]
    assert marks["states"]._color_mapping["categories"] == ["grassland", "forest"]
    np.testing.assert_allclose(marks["states"].data.sum(axis=1), 1)


@pytest.mark.parametrize(
    "source,options,key",
    [
        ("node-pies", ["-d", "prob"], "color-scale"),
        ("edge-pies", ["-d", "prob"], "mark-scale"),
        ("tip-paths", [], "mark-scale"),
    ],
)
def test_incompatible_source_scales_fail(source, options, key, monkeypatch, capsys):
    """Reject scales whose meaning does not match the source annotation."""
    spec = add(
        make_spec(tree(), {}),
        source,
        *options,
        "-id",
        "data",
        monkeypatch=monkeypatch,
        capsys=capsys,
    )
    spec = add(spec, key, "-src", "data", monkeypatch=monkeypatch, capsys=capsys)
    with pytest.raises(ValueError, match="Layer layer-2"):
        execute_spec(spec)


def test_layers_append_without_parsing_and_replay_once(monkeypatch, capsys):
    """Preserve the tree string and layer order while drawing a single tree."""
    from toytree.io.src.trees import newick

    spec = make_spec(tree(), {})
    saved = spec["tree"]
    parse = newick.parse_newick_string
    calls = []

    def record(*args, **kwargs):
        calls.append(args[0])
        return parse(*args, **kwargs)

    monkeypatch.setattr(newick, "parse_newick_string", record)
    for method, opts in (
        ("node-pies", ["-d", "prob"]),
        ("edge-pies", ["-d", "prob"]),
        ("node-bars", ["-min", "0", "-max", "height"]),
        ("tip-paths", []),
    ):
        spec = add(spec, method, *opts, monkeypatch=monkeypatch, capsys=capsys)
    assert calls == []
    assert spec["tree"] == saved
    canvas, _, _, marks = execute_spec(spec)
    assert calls == [saved]
    assert list(marks) == ["layer-1", "layer-2", "layer-3", "layer-4"]
    assert normalized(canvas).startswith("<svg")
