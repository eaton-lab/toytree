"""Edge-point annotations retain mappings and validate before mutating axes."""

import numpy as np
import pytest
import toyplot.html

import toytree
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Include a category that is hidden by a tip-only display mask."""
    tree = toytree.rtree.unittree(5, seed=9)
    return tree.set_node_data(
        "group", {n.idx: "tip" if n.is_leaf() else "internal" for n in tree}
    )


@pytest.mark.parametrize("method", ["add_edge_markers", "add_edge_labels"])
def test_saved_mapping_survives_masking_and_data_changes(tree, method):
    """Automatic keys describe the original mapping, including hidden categories."""
    canvas, axes, _ = tree.draw()
    mark = getattr(tree.annotate, method)(axes, color=("group", "Set2"), mask=(1, 0, 0))
    colors = mark._color_mapping["colors"].copy()
    tree.set_node_data("group", {n.idx: "new" for n in tree}, inplace=True)
    legend = tree.annotate.add_legend_from_annotation_marker(axes, mark)
    names = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert "tip" in names and "internal" in names and "new" not in names
    np.testing.assert_array_equal(colors, mark._color_mapping["colors"])
    toyplot.html.render(canvas)


@pytest.mark.parametrize("method", ["add_edge_markers", "add_edge_labels"])
def test_continuous_keys_and_ownership(tree, method):
    """Scales work for continuous colors, and reject unrelated axes or trees."""
    canvas, axes, _ = tree.draw()
    mark = getattr(tree.annotate, method)(axes, color=("height", "BlueRed"))
    tree.annotate.add_color_scale_from_annotation_marker(axes, mark)
    with pytest.raises(ValueError, match="Continuous"):
        tree.annotate.add_legend_from_annotation_marker(axes, mark)
    _, other_axes, _ = tree.draw()
    with pytest.raises(ValueError, match="Cartesian"):
        tree.annotate.add_color_scale_from_annotation_marker(other_axes, mark)
    with pytest.raises(ToytreeError, match="supplied tree"):
        getattr(tree.copy().annotate, method)(axes)
    toyplot.html.render(canvas)


@pytest.mark.parametrize("method", ["add_edge_markers", "add_edge_labels"])
@pytest.mark.parametrize(
    "kwargs",
    [
        {"mask": np.ones((1, 8), dtype=bool)},
        {"mask": (True,)},
        {"mask": [1] * 8},
        {"opacity": np.nan},
        {"opacity": 1.1},
        {"opacity": -1},
        {"opacity": True},
        {"opacity": np.full(8, np.inf)},
        {"xshift": np.inf},
        {"yshift": True},
        {"style": {"fill-opacity": np.nan}},
        {"style": {"stroke-width": -2}},
    ],
)
def test_bad_controls_do_not_attach_marks(tree, method, kwargs):
    """Failures leave axes unchanged, including errors hidden by masks."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ToytreeError, ValueError)):
        getattr(tree.annotate, method)(axes, **kwargs)
    assert list(axes._scenegraph.targets(axes, "render")) == before


@pytest.mark.parametrize("kwargs", [{"size": -1}, {"size": np.nan}, {"size": True}])
def test_bad_marker_sizes(tree, kwargs):
    """Reject invalid marker sizes even when all markers would be masked."""
    _, axes, _ = tree.draw()
    with pytest.raises(ToytreeError):
        tree.annotate.add_edge_markers(axes, mask=True, **kwargs)


@pytest.mark.parametrize(
    "kwargs",
    [{"font_size": -1}, {"font_size": np.inf}, {"angle": np.nan}, {"angle": [[1, 2]]}],
)
def test_bad_label_controls(tree, kwargs):
    """Reject unusable font sizes and rotation arrays before rendering."""
    _, axes, _ = tree.draw()
    with pytest.raises(ToytreeError):
        tree.annotate.add_edge_labels(axes, **kwargs)


@pytest.mark.parametrize("method", ["add_edge_markers", "add_edge_labels"])
def test_empty_masks_and_edge_arrays(tree, method):
    """Explicit edge colors align with the selected child indices."""
    canvas, axes, _ = tree.draw()
    assert getattr(tree.annotate, method)(axes, mask=True) is None
    count = tree.nnodes - 1
    mask = np.arange(count) % 2 == 0
    colors = ["red", "blue"] * (count // 2)
    mark = getattr(tree.annotate, method)(
        axes, mask=mask, color=colors, opacity=np.full(count, 0.5)
    )
    with pytest.raises(ValueError, match="mapping"):
        tree.annotate.add_legend_from_annotation_marker(axes, mark)
    toyplot.html.render(canvas)


def test_label_font_precedence_and_pixel_offsets(tree):
    """Zero is honored, None uses style, and offsets leave midpoint data unchanged."""
    canvas, axes, _ = tree.draw()
    style = {"font-size": 19, "baseline-shift": 2}
    zero = tree.annotate.add_edge_labels(axes, font_size=0, style=style)
    assert zero._style["font-size"] == 0
    labels = tree.annotate.add_edge_labels(
        axes, font_size=None, style=style, xshift=3, yshift=7
    )
    assert labels._style["font-size"] == "19px"
    assert labels._style["baseline-shift"] == -5
    assert labels._style["-toyplot-anchor-shift"] == 3
    assert style == {"font-size": 19, "baseline-shift": 2}
    markers = tree.annotate.add_edge_markers(axes, xshift=3, yshift=7)
    np.testing.assert_array_equal(markers.xshift, 3)
    np.testing.assert_array_equal(markers.yshift, 7)
    toyplot.html.render(canvas)
