"""Regression coverage for pie geometry, saved map keys, and axes controls."""

import numpy as np
import pandas as pd
import pytest
import toyplot.html

import toytree
from toytree.layout.src.get_edge_midpoints import get_edge_midpoints
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Create a small tree with both root-adjacent branches."""
    return toytree.rtree.unittree(5, seed=7)


@pytest.mark.parametrize("method", ["add_node_pie_markers", "add_edge_pie_markers"])
@pytest.mark.parametrize("data", [np.nan, -0.1, 1.1, np.inf])
def test_pies_reject_bad_probabilities(tree, method, data):
    """Selected invalid probabilities fail without adding a mark."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises(ValueError):
        getattr(tree.annotate, method)(axes, np.full(tree.nnodes, data))
    assert axes._scenegraph.targets(axes, "render") == before


@pytest.mark.parametrize("method", ["add_node_pie_markers", "add_edge_pie_markers"])
@pytest.mark.parametrize(
    "kwargs",
    [
        {"size": -1},
        {"size": True},
        {"size": np.nan},
        {"rotate": np.inf},
        {"xshift": np.nan},
        {"istroke_width": -1},
        {"ostroke_width": np.inf},
        {"mask": [1] * 9},
        {"colors": ["red"]},
    ],
)
def test_pie_controls_validate_before_render(tree, method, kwargs):
    """Malformed controls fail before adding any pie mark."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ValueError, ToytreeError)):
        getattr(tree.annotate, method)(axes, np.full(tree.nnodes, 0.4), **kwargs)
    assert axes._scenegraph.targets(axes, "render") == before


@pytest.mark.parametrize("layout", ["r", "l", "u", "d", "c", "unrooted"])
def test_edge_pies_include_every_nonroot_edge(tree, layout):
    """Both root branches and all remaining edges receive midpoint pies."""
    canvas, axes, drawing = tree.draw(layout=layout)
    values = np.tile([0.2, 0.8], (tree.nnodes - 1, 1))
    mark = tree.annotate.add_edge_pie_markers(axes, values)
    expected = get_edge_midpoints(
        drawing.etable, drawing.ntable, drawing.layout, drawing.edge_type
    )[:-1]
    np.testing.assert_allclose(mark.coordinates, expected)
    assert len(mark.coordinates) == tree.nnodes - 1
    toyplot.html.render(canvas)


@pytest.mark.parametrize("method", ["add_node_pie_markers", "add_edge_pie_markers"])
def test_pie_sparse_data_order_and_keys(tree, method):
    """Sparse data preserve metadata order and zero-weight categories."""
    tree.set_node_data(
        "p",
        {5: (0.3, 0.7, 0.0)},
        inplace=True,
        metadata={"state_labels": ("Z", "A", "M"), "type": "probabilities"},
    )
    canvas, axes, _ = tree.draw()
    mark = getattr(tree.annotate, method)(axes, "p", mask=tree.get_node_mask(5))
    legend = tree.annotate.add_legend_from_annotation_marker(axes, mark)
    names = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert names[:3] == ["Z", "A", "M"]
    assert getattr(tree.annotate, method)(axes, {}, mask=True) is None
    assert getattr(tree.annotate, method)(axes, "p", mask=True) is None
    with pytest.raises(ToytreeError, match="supplied tree"):
        getattr(tree.copy().annotate, method)(axes, np.full(tree.nnodes, 0.5))
    toyplot.html.render(canvas)


def test_pie_size_extents_and_input_copy(tree):
    """Extent fitting includes the full radius and stroke without editing input."""
    _, axes, _ = tree.draw()
    sizes = np.full(tree.nnodes, 20.0)
    mark = tree.annotate.add_node_pie_markers(
        axes,
        np.full(tree.nnodes, 0.4),
        size=sizes,
        ostroke_width=4,
        xshift=3,
        yshift=5,
    )
    _, extents = mark.extents(["x", "y"])
    np.testing.assert_allclose(extents[0], -12 + 3)
    np.testing.assert_allclose(extents[3], 12 + 5)
    np.testing.assert_array_equal(sizes, 20)


@pytest.fixture
def segments(tree):
    """Two replicates omit different categories on one valid branch."""
    dist = tree[0].dist
    return pd.DataFrame(
        {
            "map_id": [0, 1],
            "edge_id": [0, 0],
            "state": ["A", "B"],
            "t_start": [0.0, 0.0],
            "t_end": [dist, dist],
        }
    )


def test_map_colors_are_stable_across_replicates(tree, segments):
    """Each map uses the full-table palette and supports saved legends."""
    canvas, axes, _ = tree.draw()
    first = tree.annotate.add_edge_stochastic_map(axes, segments, map_id=0)
    second = tree.annotate.add_edge_stochastic_map(axes, segments, map_id=1)
    np.testing.assert_array_equal(
        first._color_mapping["colors"], second._color_mapping["colors"]
    )
    assert first.colors[0].tobytes() != second.colors[0].tobytes()
    segments.loc[:, "state"] = "changed"
    legend = tree.annotate.add_legend_from_annotation_marker(axes, first)
    names = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert names[:2] == ["A", "B"]
    toyplot.html.render(canvas)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"map_id": 0.5},
        {"width": True},
        {"opacity": 1.1},
        {"opacity": np.nan},
        {"xshift": np.inf},
        {"mask": [1] * 9},
        {"stroke_dasharray": "nan,2"},
    ],
)
def test_map_controls_are_validated(tree, segments, kwargs):
    """Map controls reject malformed values before scene mutation."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ValueError, ToytreeError)):
        tree.annotate.add_edge_stochastic_map(axes, segments, **kwargs)
    assert axes._scenegraph.targets(axes, "render") == before


def test_hidden_map_segments_still_validate(tree, segments):
    """Out-of-bounds and overlapping segments fail even on hidden branches."""
    _, axes, _ = tree.draw()
    bad = segments.copy()
    bad.loc[0, "t_end"] = tree[0].dist + 1
    with pytest.raises(ToytreeError, match="branch length"):
        tree.annotate.add_edge_stochastic_map(axes, bad, mask=True)
    bad = pd.concat([segments, segments.iloc[[0]]], ignore_index=True)
    with pytest.raises(ToytreeError, match="overlap"):
        tree.annotate.add_edge_stochastic_map(axes, bad, mask=True)
    assert tree.annotate.add_edge_stochastic_map(axes, segments, mask=True) is None
    assert tree.annotate.add_edge_stochastic_map(axes, segments.iloc[:0]) is None


def test_map_and_scale_ownership(tree, segments):
    """Annotations and tree rulers reject a different tree of equal size."""
    _, axes, drawing = tree.draw()
    other = tree.copy()
    with pytest.raises(ToytreeError, match="supplied tree"):
        other.annotate.add_edge_stochastic_map(axes, segments)
    with pytest.raises(ToytreeError, match="supplied tree"):
        other.annotate.add_axes_scale_bar_to_tree(axes)
    with pytest.raises(ToytreeError, match="supplied tree"):
        other.annotate.add_axes_scale_bar_to_mark(axes, drawing)


def test_external_ticks_are_idempotent(tree):
    """Repeated styling does not shrink the drawing further."""
    canvas, axes, _ = tree.draw()
    tree.annotate.set_axes_ticks_external(axes)
    bounds = (axes._xmin_range, axes._xmax_range, axes._ymin_range, axes._ymax_range)
    tree.annotate.set_axes_ticks_external(axes, show_domain=False)
    assert bounds == (
        axes._xmin_range,
        axes._xmax_range,
        axes._ymin_range,
        axes._ymax_range,
    )
    assert not axes.x.domain.show
    toyplot.html.render(canvas)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"expand": np.inf},
        {"expand": (0, 0, np.nan, 0)},
        {"style": {"stroke-width": -1}},
        {"behind": "yes"},
    ],
)
def test_outline_rejects_invalid_geometry(tree, kwargs):
    """Invalid outlines fail before adding a canvas overlay."""
    canvas, axes, _ = tree.draw()
    before = list(canvas._scenegraph.targets(canvas, "render"))
    with pytest.raises((ValueError, TypeError, ToytreeError)):
        tree.annotate.add_axes_box_outline(axes, **kwargs)
    assert canvas._scenegraph.targets(canvas, "render") == before


@pytest.mark.parametrize(
    "column,value",
    [
        ("map_id", 0.5),
        ("map_id", np.nan),
        ("edge_id", True),
        ("t_start", "bad"),
        ("t_end", np.inf),
    ],
)
def test_map_table_schema(tree, segments, column, value):
    """Reject malformed numeric table fields before selecting a replicate."""
    _, axes, _ = tree.draw()
    segments[column] = value
    with pytest.raises(ToytreeError):
        tree.annotate.add_edge_stochastic_map(axes, segments)


def test_straight_unrooted_segment_endpoints(tree, segments):
    """Unrooted overlays follow the actual parent-child line."""
    _, axes, drawing = tree.draw(layout="unrooted", edge_type="c")
    mark = tree.annotate.add_edge_stochastic_map(axes, segments)
    child, parent = tree.get_edges("idx")[0]
    np.testing.assert_allclose(mark.xpaths[0], drawing.ntable[[parent, child], 0])
    np.testing.assert_allclose(mark.ypaths[0], drawing.ntable[[parent, child], 1])
