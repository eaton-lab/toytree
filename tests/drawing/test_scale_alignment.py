"""Shared ruler positions preserve local clearance and independent domains."""

import numpy as np
import pytest
import toyplot.html

import toytree
from toytree.drawing.src.axes.lifecycle import invalidate_cartesian_fit_cache
from toytree.drawing.src.axes.scale_axes import (
    get_mark_scale_cartesian,
    get_toytree_scale_cartesian,
)
from toytree.utils import ToytreeError


def anchor(scale, layout):
    """Return the transverse ruler position in canvas pixels."""
    return scale._ymax_range if layout in "rl" else scale._xmin_range


def local_anchor(scale, layout):
    """Compute the unaligned ruler position from its saved geometry."""
    bounds = scale._toytree_scale_spec.bounds_getter()
    return bounds[3] if layout in "rl" else bounds[0]


def build(layout, reverse=False, masked=False, width=0.8):
    """Draw unequal-unit tree and bar rulers with different local padding."""
    tree = toytree.rtree.unittree(6, seed=123, treeheight=3)
    canvas, axes, drawing = tree.draw(layout=layout, width=700, height=550)
    mask = [False, True, True, True, True, False] if masked else None
    bars = tree.annotate.add_tip_bars(
        axes,
        data=[2, 4, 6, 8, 10, 12],
        width=width,
        depth=90,
        mask=mask,
    )
    calls = [
        lambda: tree.annotate.add_axes_scale_bar_to_tree(axes, padding=7),
        lambda: tree.annotate.add_axes_scale_bar_to_mark(axes, bars, padding=25),
    ]
    for call in calls[::-1] if reverse else calls:
        call()
    return tree, canvas, axes, drawing, bars


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
@pytest.mark.parametrize("masked,width", [(False, 0.3), (False, 1.0), (True, 0.8)])
def test_shared_baseline_and_call_order(layout, masked, width):
    """All orientations align to the outermost required local clearance."""
    anchors = []
    for reverse in (False, True):
        _, canvas, axes, drawing, bars = build(layout, reverse, masked, width)
        ts = get_toytree_scale_cartesian(axes, mark=drawing)
        bs = get_mark_scale_cartesian(axes, bars)
        raw = [local_anchor(s, layout) for s in (ts, bs)]
        expected = max(raw) if layout in "rl" else min(raw)
        assert anchor(ts, layout) == pytest.approx(expected)
        assert anchor(bs, layout) == pytest.approx(expected)
        assert ts._toytree_scale_spec.data_domain != bs._toytree_scale_spec.data_domain
        toyplot.html.render(canvas)
        assert anchor(ts, layout) == pytest.approx(anchor(bs, layout))
        anchors.append(anchor(ts, layout))
    assert anchors[0] == pytest.approx(anchors[1])


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
@pytest.mark.parametrize("target", ["tree", "mark"])
def test_opt_out_and_rejoin(layout, target):
    """Either ruler can leave and rejoin without accumulated shifts."""
    tree, canvas, axes, drawing, bars = build(layout)
    ts = get_toytree_scale_cartesian(axes, mark=drawing)
    bs = get_mark_scale_cartesian(axes, bars)
    if target == "tree":
        tree.annotate.add_axes_scale_bar_to_tree(axes, padding=7, align=False)
    else:
        tree.annotate.add_axes_scale_bar_to_mark(axes, bars, padding=25, align=False)
    for scale in (ts, bs):
        assert anchor(scale, layout) == pytest.approx(local_anchor(scale, layout))
    # Rejoin with a smaller gap; alignment must be computed afresh.
    tree.annotate.add_axes_scale_bar_to_tree(axes, padding=2)
    tree.annotate.add_axes_scale_bar_to_mark(axes, bars, padding=3)
    expected = (max if layout in "rl" else min)(
        local_anchor(s, layout) for s in (ts, bs)
    )
    for _ in range(3):
        tree.annotate.add_axes_scale_bar_to_mark(axes, bars, padding=3)
        assert anchor(ts, layout) == pytest.approx(expected)
        assert anchor(bs, layout) == pytest.approx(expected)
    toyplot.html.render(canvas)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
def test_multiple_marks_and_geometry_changes(layout):
    """New annotations and resized ranges retain ruler alignment."""
    tree, canvas, axes, drawing, bars = build(layout)
    more = tree.annotate.add_tip_bars(
        axes, data=[1, 3, 2, 4, 3, 5], offset=170, depth=50
    )
    tree.annotate.add_axes_scale_bar_to_mark(axes, more, padding=40)
    scales = [
        get_toytree_scale_cartesian(axes, mark=drawing),
        get_mark_scale_cartesian(axes, bars),
        get_mark_scale_cartesian(axes, more),
    ]
    assert np.ptp([anchor(s, layout) for s in scales]) < 1e-6
    axes._set_xmax_range(axes._xmax_range - 60)
    axes._set_ymax_range(axes._ymax_range - 30)
    invalidate_cartesian_fit_cache(axes)
    tree.annotate.add_node_markers(axes, size=18)
    toyplot.html.render(canvas)
    assert np.ptp([anchor(s, layout) for s in scales]) < 1e-6
    expected = (max if layout in "rl" else min)(local_anchor(s, layout) for s in scales)
    assert anchor(scales[0], layout) == pytest.approx(expected)


@pytest.mark.parametrize("value", [None, "tree", 1, np.nan])
def test_alignment_validation(value):
    """Only Boolean controls can change grouping policy."""
    tree, _, axes, drawing, bars = build("r")
    for method, args in [
        ("add_axes_scale_bar_to_tree", (axes,)),
        ("add_axes_scale_bar_to_mark", (axes, bars)),
        ("add_axes_scale_bar_to_mark", (axes, drawing)),
    ]:
        with pytest.raises(ToytreeError, match="align"):
            getattr(tree.annotate, method)(*args, align=value)


def test_explicit_tree_mark_opt_out():
    """Targeting a tree through the mark API preserves the align argument."""
    tree, _, axes, drawing, bars = build("r")
    tree.annotate.add_axes_scale_bar_to_mark(axes, drawing, padding=7, align=False)
    scale = get_toytree_scale_cartesian(axes, mark=drawing)
    assert anchor(scale, "r") == pytest.approx(local_anchor(scale, "r"))
