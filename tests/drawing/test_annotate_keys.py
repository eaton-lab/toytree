"""Behavioral checks for the Cartesian legend and scale API."""

import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
import pytest
import toyplot.color
import toyplot.html
import toyplot.locator

import toytree


@pytest.fixture
def tree():
    """Tree."""
    tree = toytree.rtree.unittree(10, seed=12)
    tree = tree.set_node_data("X", {i: float(i) for i in range(10)})
    return tree.set_node_data(
        "habitat", {i: ["forest", "desert", "grassland"][i % 3] for i in range(10)}
    )


def render_and_bounds(canvas, axes, mark):
    """Render and bounds."""
    root = toyplot.html.render(canvas)
    coordinates, ext = mark.extents(["x", "y"])
    x = axes.project("x", coordinates[0])
    y = axes.project("y", coordinates[1])
    bounds = np.array(
        [
            np.min(x + ext[0]),
            np.max(x + ext[1]),
            np.min(y + ext[2]),
            np.max(y + ext[3]),
        ]
    )
    assert bounds[0] >= axes._xmin_range - 0.6
    assert bounds[1] <= axes._xmax_range + 0.6
    assert bounds[2] >= axes._ymin_range - 0.6
    assert bounds[3] <= axes._ymax_range + 0.6
    return ET.tostring(root), bounds


@pytest.mark.parametrize("layout", ["r", "l", "u", "d", "c"])
@pytest.mark.parametrize("side", ["left", "right", "top", "bottom"])
def test_scale_fit_and_repeat_render(tree, layout, side):
    """Scale fit and repeat render."""
    c, a, _ = tree.draw(layout=layout, width=700, height=650)
    tile = tree.annotate.add_tip_tiles(a, "X", depth=45)
    # Simulates adding a key after a notebook has already shown the canvas.
    toyplot.html.render(c)
    mark = tree.annotate.add_color_scale_from_annotation_marker(
        a,
        tile,
        side=side,
        label="Trait value (units)",
        tick_label_style={"font_size": "14px"},
    )
    svg, bounds = render_and_bounds(c, a, mark)
    _, again = render_and_bounds(c, a, mark)
    np.testing.assert_allclose(bounds, again, atol=1e-8)
    assert b"toytree-Annotation-ColorScale" in svg
    assert b"linearGradient" in svg


@pytest.mark.parametrize(
    "layout,side,orientation",
    [
        ("r", "height", "horizontal"),
        ("l", "span", "vertical"),
        ("u", "height-", "vertical"),
        ("d", "span-", "horizontal"),
    ],
)
def test_tree_relative_sides(tree, layout, side, orientation):
    """Tree relative sides."""
    c, a, _ = tree.draw(layout=layout, width=650, height=600)
    mark = tree.annotate.add_color_scale(a, 0, 9, side=side)
    assert mark.orientation == orientation
    render_and_bounds(c, a, mark)


def test_data_anchor_and_pixel_offset(tree):
    """Data anchor and pixel offset."""
    c, a, _ = tree.draw(width=650, height=500)
    kw = dict(position=(-0.5, 4.5), gap=99, side="bottom")
    first = tree.annotate.add_legend(a, {"one": "red"}, **kw)
    second = tree.annotate.add_legend(a, {"one": "red"}, offset=(17, -13), **kw)
    np.testing.assert_equal(first.anchor, [-0.5, 4.5])
    np.testing.assert_equal(second.shift - first.shift, [17, -13])
    render_and_bounds(c, a, second)


def test_snapshot_truncation_and_no_colormap_mutation(tree):
    """Snapshot truncation and no colormap mutation."""
    cmap = toyplot.color.brewer.map("BlueRed")
    c, a, _ = tree.draw(width=650, height=500)
    tiles = tree.annotate.add_tip_tiles(a, ("X", cmap))
    assert cmap.domain.min is None and cmap.domain.max is None
    before = tiles.colors.copy()
    tree.set_node_data("X", {i: 100.0 for i in range(10)}, inplace=True)
    cmap.domain.min, cmap.domain.max = -100, 100
    scale = tree.annotate.add_color_scale_from_annotation_marker(
        a, tiles, limits=(2, 7)
    )
    assert (scale.domain_min, scale.domain_max) == (0, 9)
    assert scale.limits == (2, 7)
    for i in range(2, 8):
        np.testing.assert_equal(scale.colormap.color(i), before[i])
    gradient = scale.primitives[0][3]
    np.testing.assert_equal(gradient[0], before[2])
    np.testing.assert_equal(gradient[-1], before[7])
    render_and_bounds(c, a, scale)


@pytest.mark.parametrize("kind", ["tiles", "markers", "text", "bars", "paths"])
@pytest.mark.parametrize("categorical", [False, True])
def test_source_annotations_share_exact_mapping(tree, kind, categorical):
    """Source annotations share exact mapping."""
    c, a, _ = tree.draw(width=700, height=550)
    color = {
        "feature": "habitat" if categorical else "X",
        "cmap": "Set2" if categorical else "BlueRed",
        "reverse": True,
    }
    kwargs = {"color": color}
    if kind == "bars":
        kwargs.update(data="X", depth=50)
    if kind == "paths":
        kwargs.update(depth=40)
    source = getattr(tree.annotate, f"add_tip_{kind}")(a, **kwargs)
    if categorical:
        mark = tree.annotate.add_legend_from_annotation_marker(a, source)
        symbols = [p for p in mark.primitives if p[0] == "symbol"]
        expected = tree.get_color_mapped_feature(
            "habitat", cmap="Set2", reverse=True, tips_only=True
        )
        for item, category in zip(symbols, ["desert", "forest", "grassland"]):
            index = list(tree.get_tip_data("habitat")).index(category)
            np.testing.assert_equal(item[2]["fill"], expected[index])
    else:
        mark = tree.annotate.add_color_scale_from_annotation_marker(
            a, source, side="span"
        )
        np.testing.assert_equal(
            mark.colormap.colors(np.arange(10)), source._color_mapping["colors"]
        )
    render_and_bounds(c, a, mark)


def test_missing_and_mask_preserve_full_mapping(tree):
    """Missing and mask preserve full mapping."""
    tree = tree.set_node_data("habitat", {0: None})
    c, a, _ = tree.draw(width=700, height=500)
    tile = tree.annotate.add_tip_tiles(
        a, ("habitat", "Set2"), mask=[True] + [False] * 9
    )
    legend = tree.annotate.add_legend_from_annotation_marker(
        a, tile, labels=["Dry", "Wet", "Open"]
    )
    labels = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert labels == ["Dry", "Wet", "Open", "habitat"]
    render_and_bounds(c, a, legend)


def test_explicit_scale_and_locator(tree):
    """Explicit scale and locator."""
    c, a, _ = tree.draw(width=650, height=500)
    cmap = toyplot.color.brewer.map("BlueRed", domain_min=-1, domain_max=1)
    mark = tree.annotate.add_color_scale(
        a,
        10,
        20,
        colormap=cmap,
        limits=(12, 18),
        ticks=toyplot.locator.Extended(count=3),
    )
    assert (cmap.domain.min, cmap.domain.max) == (-1, 1)
    assert np.all((mark.ticks >= 12) & (mark.ticks <= 18))
    render_and_bounds(c, a, mark)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"length": 0},
        {"thickness": -1},
        {"gap": -1},
        {"tick_length": np.nan},
        {"limits": (7, 2)},
        {"limits": (-1, 5)},
        {"limits": (0, np.inf)},
        {"ticks": [10]},
        {"ticks": [2, 2]},
        {"ticks": [np.nan]},
        {"ticks": [1], "tick_labels": []},
        {"side": "oops"},
        {"position": (0, np.nan)},
        {"offset": (0,)},
        {"orientation": "slanted"},
        {"colormap": "Set2"},
        {"style": {"stroke_width": -1}},
    ],
)
def test_invalid_scale_inputs(tree, kwargs):
    """Invalid scale inputs."""
    _, a, _ = tree.draw()
    with pytest.raises((ValueError, TypeError)):
        tree.annotate.add_color_scale(a, 0, 9, **kwargs)


@pytest.mark.parametrize("low,high", [(0, 0), (1, 0), (np.nan, 1), (0, np.inf)])
def test_invalid_domains(tree, low, high):
    """Invalid domains."""
    _, a, _ = tree.draw()
    with pytest.raises(ValueError):
        tree.annotate.add_color_scale(a, low, high)


def test_wrong_source_and_mapping_type(tree):
    """Wrong source and mapping type."""
    _, a, _ = tree.draw()
    _, other, _ = tree.draw()
    numeric = tree.annotate.add_tip_tiles(a, "X")
    categorical = tree.annotate.add_tip_tiles(a, ("habitat", "Set2"))
    solid = tree.annotate.add_tip_tiles(a, "red")
    with pytest.raises(ValueError, match="Cartesian"):
        tree.annotate.add_color_scale_from_annotation_marker(other, numeric)
    with pytest.raises(ValueError, match="Continuous"):
        tree.annotate.add_legend_from_annotation_marker(a, numeric)
    with pytest.raises(ValueError, match="Categorical"):
        tree.annotate.add_color_scale_from_annotation_marker(a, categorical)
    with pytest.raises(ValueError, match="no retained"):
        tree.annotate.add_color_scale_from_annotation_marker(a, solid)
    with pytest.raises(TypeError, match="domain_min"):
        tree.annotate.add_color_scale_from_annotation_marker(a, numeric, domain_min=-1)
    different = tree.copy()
    different.draw(axes=a)
    with pytest.raises(ValueError, match="supplied tree"):
        different.annotate.add_color_scale_from_annotation_marker(a, numeric)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"size": 0},
        {"spacing": -1},
        {"marker": "unknown"},
        {"marker": ["o", "s"]},
        {"marker": "r0x1"},
        {"label_style": []},
    ],
)
def test_invalid_legend_inputs(tree, kwargs):
    """Invalid legend inputs."""
    _, a, _ = tree.draw()
    with pytest.raises((ValueError, TypeError)):
        tree.annotate.add_legend(a, {"test": "red"}, **kwargs)


def test_long_legend_labels_and_shapes(tree):
    """Long legend labels and shapes."""
    c, a, _ = tree.draw(width=850, height=600)
    mark = tree.annotate.add_legend(
        a,
        [("Forest habitat: shaded canopy", "green"), ("Open grassland", "gold")],
        marker=["r2x1", "d"],
        size=15,
        label="Observed environment",
        label_style={"font_size": "16px"},
        marker_style={"stroke": "black", "stroke_width": 2},
    )
    render_and_bounds(c, a, mark)


@pytest.mark.parametrize("suffix", ["png", "pdf"])
@pytest.mark.parametrize("length", [None, 160])
def test_color_scale_export(tree, tmp_path, suffix, length):
    """Color scale export."""
    pytest.importorskip("cairosvg")
    c, a, _ = tree.draw(width=650, height=500)
    mark = tree.annotate.add_color_scale(
        a, 0, 9, label="X", side="height", length=length
    )
    tree.annotate.add_legend(a, {"forest": "green", "desert": "tan"})
    path = tmp_path / f"key.{suffix}"
    toytree.save(c, path, background_color="white")
    data = path.read_bytes()
    assert data.startswith(b"%PDF" if suffix == "pdf" else b"\x89PNG")
    assert len(data) > 1500

    image_module = pytest.importorskip("PIL.Image")
    if suffix == "pdf":
        renderer = shutil.which("pdftoppm")
        if renderer is None:
            pytest.skip("PDF written; pdftoppm is required to check PDF colors.")
        subprocess.run(
            [
                renderer,
                "-png",
                "-singlefile",
                "-r",
                "96",
                str(path),
                str(tmp_path / "pdf-raster"),
            ],
            check=True,
            capture_output=True,
        )
        path = tmp_path / "pdf-raster.png"
    with image_module.open(path) as image:
        pixels = np.asarray(image.convert("RGB"))
    primitives, shift = mark.render_geometry(a)
    rectangle_length = primitives[0][1][2]
    origin = (
        np.array([a.project("x", mark.anchor[0]), a.project("y", mark.anchor[1])])
        + shift
    )
    for fraction in (0.25, 0.75):
        x = int(origin[0] + rectangle_length * fraction)
        y = int(origin[1] + 6)
        actual = pixels[y, x].astype(float)
        expected = (
            np.array(toytree.color.ToyColor(mark.colormap.color(9 * fraction)).rgb)
            * 255
        )
        np.testing.assert_allclose(actual, expected, atol=5)


@pytest.mark.parametrize("value", [2.0, np.nan])
def test_constant_and_missing_scale_diagnostics(tree, value):
    """Require an explicit meaningful domain when the source has no range."""
    tree = tree.set_node_data("X", {i: value for i in range(tree.ntips)})
    _, axes, _ = tree.draw()
    source = tree.annotate.add_tip_tiles(axes, ("X", "BlueRed"))
    with pytest.raises(ValueError, match="explicit meaningful domain"):
        tree.annotate.add_color_scale_from_annotation_marker(axes, source)


def test_categorical_data_on_continuous_palette_uses_legend(tree):
    """Categorical values still require a legend when their palette is continuous."""
    c, axes, _ = tree.draw(width=700, height=500)
    source = tree.annotate.add_tip_tiles(axes, ("habitat", "BlueRed"))
    legend = tree.annotate.add_legend_from_annotation_marker(axes, source)
    assert len([i for i in legend.primitives if i[0] == "symbol"]) == 3
    with pytest.raises(ValueError, match="Categorical"):
        tree.annotate.add_color_scale_from_annotation_marker(axes, source)
    render_and_bounds(c, axes, legend)


def test_line_legend_symbols_have_visible_strokes(tree):
    """Line symbols use entry colors for their stroke by default."""
    c, axes, _ = tree.draw(width=700, height=500)
    legend = tree.annotate.add_legend(axes, {"path": "red"}, marker="-")
    symbol = legend.primitives[0]
    assert symbol[2]["stroke"] == toytree.color.ToyColor("red")
    assert symbol[2]["stroke-width"] > 0
    render_and_bounds(c, axes, legend)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
@pytest.mark.parametrize("side", ["span", "height", "span-", "height-"])
@pytest.mark.parametrize("length", [None, 137.0])
def test_scale_rectangle_aligns_to_tree_dimension(tree, layout, side, length):
    """Align the rectangle, independently of tick/title width, after refitting."""
    canvas, axes, tmark = tree.draw(layout=layout, width=720, height=550)
    tiles = tree.annotate.add_tip_tiles(axes, "X")
    scale = tree.annotate.add_color_scale_from_annotation_marker(
        axes,
        tiles,
        side=side,
        length=length,
        label="A title that should not move the rectangle center",
        tick_labels=["low", "second", "middle", "fourth", "high endpoint"],
    )
    dimension = (
        (1 if layout in "rl" else 0)
        if side.startswith("span")
        else (0 if layout in "rl" else 1)
    )
    axis = "xy"[dimension]
    points = tmark.ttable if side.startswith("span") else tmark.ntable
    expected_domain = [points[:, dimension].min(), points[:, dimension].max()]
    assert scale.scale_axis == axis
    for add_more in (False, True):
        if add_more:
            tree.annotate.add_tip_bars(axes, "X", depth=85, offset=40)
        render_and_bounds(canvas, axes, scale)
        primitives, shift = scale.render_geometry(axes)
        geometry = primitives[0][1]
        origin = axes.project(axis, scale.anchor[dimension]) + shift[dimension]
        endpoints = origin + np.array([geometry[dimension], geometry[dimension + 2]])
        expected = np.sort(axes.project(axis, expected_domain))
        np.testing.assert_allclose(endpoints.mean(), expected.mean(), atol=1e-8)
        if length is None:
            np.testing.assert_allclose(endpoints, expected, atol=1e-8)
        else:
            assert endpoints[1] - endpoints[0] == pytest.approx(length)


@pytest.mark.parametrize("layout", ["r", "u"])
@pytest.mark.parametrize("length", [None, 157])
def test_scale_offset_is_pixels_and_position_centers_rectangle(tree, layout, length):
    """Offset shifts the rectangle in px while position sets its data center."""
    canvas, axes, _ = tree.draw(layout=layout, width=700, height=550)
    plain = tree.annotate.add_color_scale(axes, 0, 9, length=length)
    moved = tree.annotate.add_color_scale(axes, 0, 9, length=length, offset=(23, -17))
    toyplot.html.render(canvas)

    def rectangle_center(mark):
        primitives, shift = mark.render_geometry(axes)
        x1, y1, x2, y2 = primitives[0][1]
        return (
            np.array(
                [axes.project("x", mark.anchor[0]), axes.project("y", mark.anchor[1])]
            )
            + shift
            + [(x1 + x2) / 2, (y1 + y2) / 2]
        )

    np.testing.assert_allclose(
        rectangle_center(moved) - rectangle_center(plain), [23, -17]
    )
    positioned = tree.annotate.add_color_scale(
        axes, 0, 9, length=length, position=(-0.25, 2), offset=(11, 7)
    )
    toyplot.html.render(canvas)
    expected = [axes.project("x", -0.25) + 11, axes.project("y", 2) + 7]
    np.testing.assert_allclose(rectangle_center(positioned), expected)


@pytest.mark.parametrize("kwargs", [{}, {"label": None}, {"label": "Trait X"}])
def test_scale_label_and_stroke_defaults(tree, kwargs):
    """Omitted or None labels draw no title, and strokes default to #262626."""
    _, axes, _ = tree.draw()
    tiles = tree.annotate.add_tip_tiles(axes, "X")
    scale = tree.annotate.add_color_scale_from_annotation_marker(axes, tiles, **kwargs)
    assert scale.length is None
    text = [p for p in scale.primitives if p[0] == "text"]
    assert len(text) == 5 + (kwargs.get("label") is not None)
    assert scale.primitives[0][2]["stroke"] == "#262626"
    assert all(p[2]["stroke"] == "#262626" for p in scale.primitives if p[0] == "line")


def test_nonultrametric_height_uses_farthest_tip():
    """An asymmetric non-ultrametric tree uses the full drawn height."""
    tree = toytree.tree("((a:1,b:3):2,c:2);")
    canvas, axes, tmark = tree.draw(width=700, height=450)
    scale = tree.annotate.add_color_scale(axes, 0, 1, side="height")
    render_and_bounds(canvas, axes, scale)
    np.testing.assert_allclose(
        scale.data_domain, [tmark.ntable[:, 0].min(), tmark.ntable[:, 0].max()]
    )


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
@pytest.mark.parametrize(
    "side", ["span", "span+", "span-", "height", "height+", "height-"]
)
@pytest.mark.parametrize("from_marker", [False, True])
def test_legend_and_scale_share_tree_relative_sides(tree, layout, side, from_marker):
    """Every legend entry point uses the same side convention as color scales."""
    canvas, axes, tree_mark = tree.draw(layout=layout, width=750, height=600)
    if from_marker:
        source = tree.annotate.add_tip_tiles(axes, ("habitat", "Set2"))
        legend = tree.annotate.add_legend_from_annotation_marker(
            axes, source, side=side
        )
    else:
        legend = tree.annotate.add_legend(axes, {"forest": "green"}, side=side)
    scale = tree.annotate.add_color_scale(axes, 0, 9, side=side)
    if side.startswith("span"):
        physical = {"r": "right", "l": "left", "u": "top", "d": "bottom"}[layout]
    else:
        physical = "top" if layout in "rl" else "right"
    if side.endswith("-"):
        physical = {"right": "left", "left": "right", "top": "bottom", "bottom": "top"}[
            physical
        ]
    dimension = 0 if physical in ("left", "right") else 1
    endpoint = 0 if physical in ("left", "bottom") else 1
    expected = tree_mark.domain("xy"[dimension])[endpoint]
    assert legend.anchor[dimension] == pytest.approx(expected)
    assert scale.anchor[dimension] == pytest.approx(expected)
    _, bounds = render_and_bounds(canvas, axes, legend)
    boundary = axes.project("xy"[dimension], expected)
    if physical == "left":
        assert bounds[1] < boundary
    elif physical == "right":
        assert bounds[0] > boundary
    elif physical == "top":
        assert bounds[3] < boundary
    else:
        assert bounds[2] > boundary


def test_normalized_scale_helper_export_and_docstrings():
    """The package and tree API expose the normalized name with standalone help."""
    import inspect

    names = [
        "add_legend",
        "add_legend_from_annotation_marker",
        "add_color_scale",
        "add_color_scale_from_annotation_marker",
    ]
    tree = toytree.rtree.unittree(3, seed=12)
    for name in names:
        function = getattr(toytree.annotate, name)
        assert callable(getattr(tree.annotate, name))
        assert name in toytree.annotate.__all__
        doc = inspect.getdoc(function)
        for section in [
            "Parameters",
            "Returns",
            "Raises",
            "Notes",
            "See Also",
            "Examples",
        ]:
            assert section in doc
        for parameter in inspect.signature(function).parameters:
            assert parameter in doc
        for option in ["side", "position", "offset", "gap", "label"]:
            assert option in doc
        assert "DATA units" in doc and "PX units" in doc


@pytest.mark.parametrize("orientation", ["horizontal", "vertical"])
@pytest.mark.parametrize("overrides", [{}, {"baseline_shift": -9, "anchor_shift": 11}])
def test_tick_label_bounds_track_svg_style_displacement(tree, orientation, overrides):
    """Style offsets move SVG glyphs and fitting bounds by the same distance."""
    from toytree.drawing.src.marks.mark_annotation_key import primitive_bounds

    canvas, axes, _ = tree.draw(width=700, height=500)
    scale = tree.annotate.add_color_scale(
        axes,
        0,
        1,
        orientation=orientation,
        length=160,
        ticks=[0.5],
        tick_label_style=overrides,
    )
    text = next(p for p in scale.primitives if p[0] == "text")
    tick = next(p for p in scale.primitives if p[0] == "line")
    # The text anchor starts at the tick endpoint: spacing comes from style.
    assert text[1][:2] == tick[1][2:]
    reference_style = dict(text[2])
    reference_style.update({"baseline-shift": 0, "-toyplot-anchor-shift": 0})
    reference = (text[0], text[1], reference_style)
    rendered_positions = []
    for primitive in (reference, text):
        root = ET.Element("g")
        toyplot.html._draw_text(root, primitive[1][2], style=primitive[2])
        glyph = next(root.iter("text"))
        rendered_positions.append([float(glyph.get("x")), float(glyph.get("y"))])
    displacement = np.diff(rendered_positions, axis=0)[0]
    expected = (
        [11, 9] if overrides else ([0, 5] if orientation == "horizontal" else [5, 0])
    )
    np.testing.assert_allclose(displacement, expected)
    bounds_change = primitive_bounds([text]) - primitive_bounds([reference])
    np.testing.assert_allclose(bounds_change, displacement[[0, 0, 1, 1]])
    render_and_bounds(canvas, axes, scale)


def test_node_marker_legend_for_simulated_er_states():
    """Node markers retain the exact category colors used in the user's example."""
    tree = toytree.rtree.unittree(20, seed=123)
    tree.pcm.simulate_discrete_trait(
        nstates=3,
        model="ER",
        rate_scalar=0.4,
        state_labels=["A", "B", "C"],
        name="state_er",
        inplace=True,
        seed=123,
    )
    canvas, axes, _ = tree.draw(
        width=600,
        height=350,
        layout="d",
        scale_bar=True,
        tip_labels_style={"font-size": 12},
        label="3-state trait simulated under the ER model",
    )
    source = tree.annotate.add_node_markers(axes, size=9, color="state_er", mask=False)
    original_values = tree.get_node_data("state_er").to_numpy().copy()
    original_colors = source.colors.copy()
    # The legend must describe the existing drawing even after data changes.
    tree.set_node_data(
        "state_er",
        {i: "replacement" for i in range(tree.nnodes)},
        metadata={},
        inplace=True,
    )
    legend = tree.annotate.add_legend_from_annotation_marker(axes, source)
    labels = [p[1][2] for p in legend.primitives if p[0] == "text"]
    categories = sorted(set(original_values))
    assert labels == categories + ["state_er"]
    symbols = [p for p in legend.primitives if p[0] == "symbol"]
    for symbol, state in zip(symbols, categories):
        index = np.flatnonzero(original_values == state)[0]
        np.testing.assert_equal(symbol[2]["fill"], original_colors[index])
    render_and_bounds(canvas, axes, legend)


def test_node_marker_scale_keeps_full_node_domain_under_mask(tree):
    """A node scale retains internal-node values even when only tips are visible."""
    tree = tree.set_node_data("X", {tree.nnodes - 1: 30.0})
    canvas, axes, _ = tree.draw(width=700, height=500)
    source = tree.annotate.add_node_markers(
        axes, color=("X", "BlueRed"), mask=(1, 0, 0)
    )
    scale = tree.annotate.add_color_scale_from_annotation_marker(axes, source)
    assert (scale.domain_min, scale.domain_max) == (0, 30)
    for index, color in enumerate(source.colors):
        np.testing.assert_equal(scale.colormap.color(index), color)
    render_and_bounds(canvas, axes, scale)


def test_source_without_annotation_metadata_has_actionable_error(tree):
    """Unsupported or older marks should not be mistaken for another tree."""
    _, axes, tree_mark = tree.draw()
    from toytree.drawing.src.marks.mark_annotation import AnnotationMarker

    source = AnnotationMarker(
        ntable=tree_mark.ttable,
        sizes=np.repeat(8, tree.ntips),
        shapes=np.repeat("o", tree.ntips),
        colors=None,
        opacity=np.ones(tree.ntips),
        xshift=0,
        yshift=0,
        style={"fill": "red"},
    )
    axes.add_mark(source)
    with pytest.raises(ValueError, match="Recreate"):
        tree.annotate.add_legend_from_annotation_marker(axes, source)


@pytest.mark.parametrize("source_kind", ["node_markers", "tip_markers", "tip_tiles"])
@pytest.mark.parametrize(
    "overrides,expected_color,expected_width",
    [
        ({}, "#262626", 2.5),
        ({"marker_style": {"stroke": "black"}}, "black", 2.5),
        ({"marker_style": {"stroke": "purple", "stroke_width": 3}}, "purple", 3),
        ({"marker_style": {"stroke": "black", "stroke_width": 0}}, "black", 0),
        ({"marker_style": {"stroke": "none"}}, "none", 2.5),
    ],
)
def test_legend_inherits_stroke_and_applies_overrides(
    tree, source_kind, overrides, expected_color, expected_width
):
    """Rendered legend outlines inherit source paint, with explicit overrides."""
    from copy import deepcopy

    canvas, axes, _ = tree.draw(width=750, height=500)
    source = getattr(tree.annotate, f"add_{source_kind}")(
        axes,
        color=("habitat", "Set2"),
        style={"stroke": "#262626", "stroke_width": 2.5, "stroke_opacity": 0.7},
    )
    before = deepcopy(source.style)
    legend = tree.annotate.add_legend_from_annotation_marker(axes, source, **overrides)
    for primitive in legend.primitives:
        if primitive[0] == "symbol":
            assert primitive[2]["stroke-width"] == expected_width
            assert toytree.color.ToyColor(
                primitive[2]["stroke"]
            ) == toytree.color.ToyColor(expected_color)
            assert primitive[2]["stroke-opacity"] == 0.7
    assert source.style == before
    # Check the actual SVG symbol group too: a color without a nonzero width
    # is legal SVG, but is exactly the invisible-outline failure being fixed.
    root = toyplot.html.render(canvas)
    group = next(
        g for g in root.iter("g") if g.get("class") == "toytree-Annotation-Legend"
    )
    symbols = [
        g for g in group if g.get("style") and list(g)[0].tag in ("circle", "rect")
    ]
    assert symbols
    for symbol in symbols:
        style = dict(
            part.split(":", 1) for part in symbol.get("style").split(";") if ":" in part
        )
        assert float(style["stroke-width"]) == expected_width
    render_and_bounds(canvas, axes, legend)


@pytest.mark.parametrize("marker", ["o", "-"])
@pytest.mark.parametrize("width", [None, 0])
def test_explicit_legend_stroke_without_width_is_visible(tree, marker, width):
    """Specifying a stroke alone uses 1px; an explicit zero is respected."""
    _, axes, _ = tree.draw()
    style = {"stroke": "black"}
    if width is not None:
        style["stroke_width"] = width
    legend = tree.annotate.add_legend(
        axes, {"A": "red"}, marker=marker, marker_style=style
    )
    assert legend.primitives[0][2]["stroke-width"] == (1 if width is None else width)


def test_explicit_stroke_can_enable_outline_on_unoutlined_source(tree):
    """A stroke-only override can add an outline when the source width was zero."""
    _, axes, _ = tree.draw()
    source = tree.annotate.add_node_markers(
        axes, color=("habitat", "Set2"), style={"stroke_width": 0}
    )
    legend = tree.annotate.add_legend_from_annotation_marker(
        axes, source, marker_style={"stroke": "black"}
    )
    assert source.style["stroke-width"] == 0
    assert legend.primitives[0][2]["stroke-width"] == 1


@pytest.mark.parametrize("source_kind", ["array", "feature", "mapping", "binary"])
@pytest.mark.parametrize("layout", ["r", "d"])
def test_node_pie_legend_uses_filled_state_symbols(tree, source_kind, layout):
    """Column colors survive masking and zero weights, without drawing wedges."""
    canvas, axes, _ = tree.draw(layout=layout, width=750, height=500)
    probabilities = np.tile([0.3, 0.7, 0.0], (tree.nnodes, 1))
    data = probabilities
    if source_kind == "feature":
        tree.set_node_data(
            "posterior", dict(enumerate(map(tuple, probabilities))), inplace=True
        )
        data = "posterior"
    elif source_kind == "mapping":
        data = dict(enumerate(map(tuple, probabilities)))
    elif source_kind == "binary":
        data = probabilities[:, 0]  # Expanded in pie-column order: p, 1-p.
    source = tree.annotate.add_node_pie_markers(
        axes,
        data,
        colors="Set2",
        mask=(False, True, True),
        ostroke="purple",
        ostroke_width=2.5,
        istroke="red",
        istroke_width=4,
    )
    original_colors = source.colors.copy()
    original_data = source.data.copy()
    nstates = source.data.shape[1]
    # Explicit names must preserve the caller's order, not sort alphabetically.
    labels = ["Z", "A", "M"][:nstates]
    legend = tree.annotate.add_legend_from_annotation_marker(
        axes,
        source,
        labels=labels,
        label=None,
    )
    symbols = [p for p in legend.primitives if p[0] == "symbol"]
    assert len(symbols) == nstates
    assert [p[1][2] for p in legend.primitives if p[0] == "text"] == labels
    for symbol, color in zip(symbols, original_colors):
        np.testing.assert_equal(symbol[2]["fill"], color)
        assert symbol[2]["stroke"] == "purple"
        assert symbol[2]["stroke-width"] == 2.5
    np.testing.assert_equal(source.colors, original_colors)
    np.testing.assert_equal(source.data, original_data)

    root = toyplot.html.render(canvas)
    group = next(
        g for g in root.iter("g") if g.get("class") == "toytree-Annotation-Legend"
    )
    assert len(list(group.iter("circle"))) == nstates
    assert not list(group.iter("path"))
    render_and_bounds(canvas, axes, legend)


def test_node_pie_legend_default_order_and_snapshot(tree):
    """State indices keep numeric column order and the saved feature palette."""
    # Eleven categories catches accidental lexicographic ordering (0, 1, 10, 2).
    weights = np.full((tree.nnodes, 11), 1 / 11)
    tree.set_node_data("posterior", dict(enumerate(map(tuple, weights))), inplace=True)
    canvas, axes, _ = tree.draw(width=750, height=600)
    source = tree.annotate.add_node_pie_markers(axes, "posterior", colors="Spectral")
    original_colors = source.colors.copy()
    tree.set_node_data("posterior", {0: (1.0, 0.0)}, inplace=True)
    legend = tree.annotate.add_legend_from_annotation_marker(axes, source)
    assert [p[1][2] for p in legend.primitives if p[0] == "text"] == [
        *map(str, range(11)),
        "posterior",
    ]
    for symbol, color in zip(
        (p for p in legend.primitives if p[0] == "symbol"), original_colors
    ):
        np.testing.assert_equal(symbol[2]["fill"], color)
    render_and_bounds(canvas, axes, legend)


@pytest.mark.parametrize("shape", ["o", "s"])
def test_node_pie_legend_explicit_palette_and_style_overrides(tree, shape):
    """Repeated colors remain separate states and outer-stroke overrides work."""
    _, axes, _ = tree.draw()
    colors = [toytree.color.ToyColor(value) for value in ["blue", "red", "blue"]]
    source = tree.annotate.add_node_pie_markers(
        axes,
        np.tile([0.2, 0.3, 0.5], (tree.nnodes, 1)),
        colors=colors,
        ostroke_width=0,
    )
    legend = tree.annotate.add_legend_from_annotation_marker(
        axes,
        source,
        marker=shape,
        marker_style={"stroke": "black"},
    )
    symbols = [p for p in legend.primitives if p[0] == "symbol"]
    assert len(symbols) == 3
    for symbol, color in zip(symbols, colors):
        assert symbol[1][3] == shape
        np.testing.assert_equal(symbol[2]["fill"], color)
        assert symbol[2]["stroke"] == "black"
        assert symbol[2]["stroke-width"] == 1
    assert source.ostroke_width == 0


def test_node_pie_legend_rejects_wrong_owner_labels_and_scale(tree):
    """Pie legends retain the same ownership and mapping checks as other keys."""
    _, axes, _ = tree.draw()
    source = tree.annotate.add_node_pie_markers(axes, np.full(tree.nnodes, 0.4))
    with pytest.raises(ValueError, match="one label"):
        tree.annotate.add_legend_from_annotation_marker(axes, source, labels=["one"])
    with pytest.raises(ValueError, match="Categorical"):
        tree.annotate.add_color_scale_from_annotation_marker(axes, source)
    _, other_axes, _ = tree.draw()
    with pytest.raises(ValueError, match="Cartesian"):
        tree.annotate.add_legend_from_annotation_marker(other_axes, source)
    other_tree = tree.copy()
    other_tree.draw(axes=axes)
    with pytest.raises(ValueError, match="supplied tree"):
        other_tree.annotate.add_legend_from_annotation_marker(axes, source)
