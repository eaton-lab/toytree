"""Node annotations validate atomically and preserve geometry and color keys."""

import re

import numpy as np
import pytest
import toyplot.html

import toytree
from toytree.utils import ToytreeError

METHODS = ["add_node_markers", "add_node_labels", "add_node_bars"]


@pytest.fixture
def tree():
    """Provide tip and internal categories for masked color-key tests."""
    tree = toytree.rtree.unittree(5, seed=9)
    return tree.set_node_data(
        "group", {n.idx: "tip" if n.is_leaf() else "internal" for n in tree}
    )


def annotate(tree, axes, method, **kwargs):
    """Call each method with valid default inputs."""
    if method == "add_node_bars":
        kwargs = {"bar_min": 0.1, "bar_max": 0.9, **kwargs}
    return getattr(tree.annotate, method)(axes, **kwargs)


@pytest.mark.parametrize("method", METHODS)
def test_mapping_saved_before_masking(tree, method):
    """Keys retain hidden categories and ignore later feature changes."""
    canvas, axes, _ = tree.draw()
    mark = annotate(tree, axes, method, color=("group", "Set2"), mask=(1, 0, 0))
    colors = mark._color_mapping["colors"].copy()
    tree.set_node_data("group", {n.idx: "new" for n in tree}, inplace=True)
    legend = tree.annotate.add_legend_from_annotation_marker(axes, mark)
    names = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert "tip" in names and "internal" in names and "new" not in names
    np.testing.assert_array_equal(colors, mark._color_mapping["colors"])
    toyplot.html.render(canvas)


@pytest.mark.parametrize("method", METHODS)
def test_continuous_mapping_and_source_tree(tree, method):
    """Scales use the saved mapping and enforce tree and axes ownership."""
    canvas, axes, _ = tree.draw()
    mark = annotate(tree, axes, method, color=("height", "BlueRed"))
    tree.annotate.add_color_scale_from_annotation_marker(axes, mark)
    with pytest.raises(ToytreeError, match="supplied tree"):
        annotate(tree.copy(), axes, method)
    _, other, _ = tree.draw()
    with pytest.raises(ValueError, match="Cartesian"):
        tree.annotate.add_color_scale_from_annotation_marker(other, mark)
    toyplot.html.render(canvas)


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize(
    "kwargs",
    [
        {"mask": np.ones((1, 9), dtype=bool)},
        {"mask": [1] * 9},
        {"mask": (True,)},
        {"mask": [True] * 8},
        {"opacity": np.nan},
        {"opacity": 1.1},
        {"opacity": -1},
        {"opacity": True},
        {"opacity": np.full(9, np.inf)},
        {"xshift": np.inf},
        {"yshift": True},
        {"style": {"fill-opacity": np.nan}},
        {"style": {"stroke-width": -2}},
        {"style": []},
    ],
)
def test_invalid_input_does_not_add_mark(tree, method, kwargs):
    """Reject malformed controls before mutating the scene graph."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ToytreeError, TypeError, ValueError)):
        annotate(tree, axes, method, **kwargs)
    assert axes._scenegraph.targets(axes, "render") == before


@pytest.mark.parametrize("method", METHODS)
def test_empty_mask_and_defaults(tree, method):
    """Preserve default node selection and validate even hidden annotations."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    assert annotate(tree, axes, method, mask=np.bool_(True)) is None
    assert axes._scenegraph.targets(axes, "render") == before
    mark = annotate(tree, axes, method)
    if method != "add_node_labels":
        assert len(mark.ntable) == tree.nnodes - tree.ntips
    with pytest.raises(ToytreeError):
        annotate(tree, axes, method, mask=True, opacity=np.nan)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
def test_bar_geometry_tracks_tree_baselines(tree, layout):
    """Interval centers stay at nodes in every translated linear layout."""
    canvas, axes, drawing = tree.draw(layout=layout, xbaseline=4, ybaseline=7)
    heights = tree.get_node_data("height").to_numpy()
    mark = tree.annotate.add_node_bars(
        axes,
        heights - 0.1,
        heights + 0.1,
        size=0.4,
        mask=False,
    )
    np.testing.assert_allclose(mark.xtable.mean(axis=1), drawing.ntable[:, 0])
    np.testing.assert_allclose(mark.ytable.mean(axis=1), drawing.ntable[:, 1])
    if layout in "rl":
        np.testing.assert_allclose(np.diff(mark.xtable), 0.2)
        np.testing.assert_allclose(np.diff(mark.ytable), 0.4)
    else:
        np.testing.assert_allclose(np.diff(mark.xtable), 0.4)
        np.testing.assert_allclose(np.diff(mark.ytable), 0.2)
    toyplot.html.render(canvas)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"bar_min": 2, "bar_max": 1},
        {"bar_min": np.nan},
        {"bar_max": np.inf},
        {"size": -1},
        {"size": True},
        {"size": [[1] * 9]},
        {"z_index": 0.5},
        {"z_index": True},
    ],
)
def test_invalid_bars(tree, kwargs):
    """Reject invalid interval limits, thickness, and drawing order."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises(ToytreeError):
        annotate(tree, axes, "add_node_bars", **kwargs)
    assert axes._scenegraph.targets(axes, "render") == before


@pytest.mark.parametrize(
    "drawing", [{"layout": "c"}, {"layout": "unrooted"}, {"use_edge_lengths": False}]
)
def test_bars_reject_incompatible_coordinates(tree, drawing):
    """Height intervals require a linear branch-length coordinate system."""
    _, axes, _ = tree.draw(**drawing)
    with pytest.raises(ToytreeError, match="require"):
        annotate(tree, axes, "add_node_bars")


def test_bar_shifts_match_documented_screen_directions(tree):
    """Rendered rectangles move right and down by the requested pixels."""
    canvas, axes, _ = tree.draw()
    annotate(tree, axes, "add_node_bars", xshift=0, yshift=0)
    annotate(tree, axes, "add_node_bars", xshift=3, yshift=7)
    root = toyplot.html.render(canvas)
    groups = root.findall('.//g[@class="toytree-Annotation-Rect"]')
    positions = [
        np.array(
            [
                float(v)
                for v in re.findall(
                    r"[-\d.e+]+", g.find("g").get("transform").removeprefix("translate")
                )
            ]
        )
        for g in groups
    ]
    # New bars default to the back of the rendering order.
    np.testing.assert_allclose(positions[0] - positions[1], [3, 7], atol=1e-5)


@pytest.mark.parametrize("method", METHODS)
def test_annotations_invalidate_render_cache(tree, method):
    """Adding annotations after rendering invalidates cached geometry."""
    canvas, axes, _ = tree.draw()
    toyplot.html.render(canvas)
    assert axes._finalized is not None
    annotate(tree, axes, method)
    assert axes._finalized is None
    toyplot.html.render(canvas)


def test_label_font_style_and_numeric_validation(tree):
    """Explicit zero sizes and font precedence preserve the caller style."""
    _, axes, _ = tree.draw()
    style = {"font-size": 19, "baseline-shift": 2}
    zero = tree.annotate.add_node_labels(axes, font_size=0, style=style)
    assert zero._style["font-size"] == 0
    mark = tree.annotate.add_node_labels(
        axes,
        font_size=None,
        style=style,
        xshift=3,
        yshift=7,
    )
    assert mark._style["font-size"] == "19px"
    assert mark._style["baseline-shift"] == -5
    assert style == {"font-size": 19, "baseline-shift": 2}
    for kwargs in [
        {"angle": np.inf},
        {"angle": True},
        {"font_size": -1},
        {"font_size": np.nan},
    ]:
        with pytest.raises(ToytreeError):
            tree.annotate.add_node_labels(axes, **kwargs)


def test_bar_features_require_finite_endpoints(tree):
    """Missing bounds remain invalid even on hidden tips."""
    tree = tree.set_node_data("lower", {0: np.nan}, default=0.1)
    _, axes, _ = tree.draw()
    with pytest.raises(ToytreeError, match="finite"):
        tree.annotate.add_node_bars(axes, "lower", 1.0)


def test_disabled_labels_return_none(tree):
    """Disabled text does not create an empty mark."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    for labels in (None, False):
        assert tree.annotate.add_node_labels(axes, labels=labels) is None
    assert axes._scenegraph.targets(axes, "render") == before
