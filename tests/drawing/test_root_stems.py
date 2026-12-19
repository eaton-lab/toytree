"""Independent geometry, compatibility, and selection checks for root stems."""

import numpy as np
import pytest
import toyplot.html

import toytree
from toytree.drawing.src.geometry.path_edges import get_tree_edge_polylines
from toytree.drawing.src.geometry.root_stem import edge_midpoints
from toytree.utils import ToytreeError

LAYOUTS = ["r", "l", "u", "d", "c", "c0-20", "c0-270", "c350-370"]


def tree(stem=2):
    """Create a named tree with an independently assigned stem."""
    result = toytree.tree("((a:1,b:1)AB:1,c:2)R;")
    result.treenode._dist = stem
    return result


@pytest.mark.parametrize("layout", LAYOUTS)
@pytest.mark.parametrize("stem", [0, 0.1, 20])
@pytest.mark.parametrize("lengths", [True, False])
def test_geometry_and_source(layout, stem, lengths):
    """Check displayed distances, root placement, and unchanged tree data."""
    t = tree(stem)
    before = [(n.idx, n.dist, n.height, n.name, n.up) for n in t]
    _, _, old = t.draw(layout=layout, root_stem=False, use_edge_lengths=lengths)
    c, a, m = t.draw(layout=layout, use_edge_lengths=lengths, xbaseline=7, ybaseline=-3)
    np.testing.assert_array_equal(m.etable, t.get_edges("idx"))
    assert m.ntable.shape == (t.nnodes, 2)
    if not stem:
        assert m.stem_coords is None
        np.testing.assert_allclose(m.ntable, old.ntable + [7, -3])
    else:
        display = stem if lengths else 1
        assert np.linalg.norm(np.diff(m.stem_coords, axis=0)) == pytest.approx(display)
        np.testing.assert_allclose(m.stem_coords[1], m.ntable[-1])
        if layout.startswith("c"):
            radii = np.linalg.norm(m.ntable - [7, -3], axis=1)
            oldradii = np.linalg.norm(old.ntable, axis=1)
            np.testing.assert_allclose(radii - oldradii, display)
            angle = np.mean(m.node_angles[[n.idx for n in t.treenode.children]])
            np.testing.assert_allclose(
                m.ntable[-1],
                [7, -3] + display * np.array([np.cos(angle), np.sin(angle)]),
            )
        else:
            np.testing.assert_allclose(m.ntable, old.ntable + [7, -3])
    toyplot.html.render(c)
    assert before == [(n.idx, n.dist, n.height, n.name, n.up) for n in t]


@pytest.mark.parametrize("layout", LAYOUTS)
@pytest.mark.parametrize(
    "newick", ["a;", "(a:1);", "(a:1,b:1,c:1);", "((a:0,b:0):0,c:0);"]
)
def test_small_degenerate_shapes(layout, newick):
    """Render one-tip, unary, multifurcating, and collapsed crowns."""
    t = toytree.tree(newick)
    t.treenode._dist = 3
    c, _, m = t.draw(layout=layout, ts="r", scale_bar=True)
    assert np.isfinite(m.ntable).all()
    assert np.linalg.norm(m.stem_coords[1] - m.stem_coords[0]) == pytest.approx(3)
    toyplot.html.render(c)


@pytest.mark.parametrize("value", [-1, np.inf, np.nan])
@pytest.mark.parametrize("layout", LAYOUTS)
def test_invalid_stems(value, layout):
    """Validate only stems on active supported layouts."""
    t = tree(value)
    with pytest.raises(ToytreeError, match="stem distance"):
        t.draw(layout=layout)
    t.draw(layout=layout, root_stem=False)
    c, _, m = t.draw(layout="unrooted")
    assert m.stem_coords is None
    toyplot.html.render(c)


@pytest.mark.parametrize("layout", ["r", "c", "unrooted"])
@pytest.mark.parametrize("visible", [True, False])
@pytest.mark.parametrize("full", [True, False])
def test_edge_style_vectors(layout, visible, full):
    """Keep both array lengths valid regardless of stem visibility."""
    t = tree()
    n = t.nnodes if full else t.nnodes - 1
    c, _, m = t.draw(
        layout=layout,
        root_stem=visible,
        edge_colors=["red"] * n,
        edge_widths=[7] * n,
        edge_style={"stroke": "blue", "stroke-width": 3},
    )
    assert len(m.edge_widths) == t.nnodes
    assert m.edge_widths[-1] == (7 if full else 3)
    from toytree.color import ToyColor

    assert m.edge_colors[-1] == ToyColor("red" if full else "blue")
    toyplot.html.render(c)


@pytest.mark.parametrize("layout", LAYOUTS)
def test_explicit_annotations(layout):
    """Place explicitly selected annotations at the stem midpoint."""
    t = tree()
    c, a, m = t.draw(layout=layout)
    mid = m.stem_coords.mean(axis=0)
    points = t.annotate.add_edge_markers(a, mask=(0, 0, 1), size=10)
    np.testing.assert_allclose(points.ntable, [mid])
    pies = t.annotate.add_edge_pie_markers(
        a, np.tile([0.2, 0.8], (t.nnodes, 1)), mask=(0, 0, 1)
    )
    np.testing.assert_allclose(pies.coordinates, [mid])
    overlay = t.annotate.add_edges(
        a, color=["red"] * t.nnodes, mask=(0, 0, 1), use_color_gradient=True
    )
    assert len(overlay.xpaths) == 1
    np.testing.assert_array_equal(overlay.start_colors, overlay.end_colors)
    t.annotate.add_edge_labels(a, labels="name", mask=(0, 0, 1))
    assert (
        t.annotate.add_edge_markers(a, mask=(0, 0, 1), size=[5] * (t.nnodes - 1))
        is None
    )
    assert t.annotate.add_edges(a, mask=(0, 0, 1), width=[5] * (t.nnodes - 1)) is None
    ordinary = t.annotate.add_edge_markers(a, mask=False)
    assert len(ordinary.ntable) == t.nnodes - 1
    toyplot.html.render(c)


@pytest.mark.parametrize("layout", LAYOUTS)
def test_bounds_include_stem_and_arcs(layout):
    """Include exact arc extrema, stroke padding, and ruler span."""
    t = tree(8)
    c, a, m = t.draw(layout=layout, edge_widths=20, scale_bar=True)
    xs, ys, _ = get_tree_edge_polylines(None, m, space="data", arc_steps=200)
    for axis, paths in [("x", xs), ("y", ys)]:
        lo, hi = m.domain(axis)
        values = np.concatenate(paths)
        assert values.min() >= lo - 1e-10
        assert values.max() <= hi + 1e-10
    if not layout.startswith("c"):
        scale_mark = a._toytree_scale_axes._toytree_tree_domain_mark
        for axis in ("x", "y"):
            np.testing.assert_allclose(scale_mark.domain(axis), m.domain(axis))
    coords, extents = m.extents(["x", "y"])
    assert extents[0][-1] <= -10
    assert extents[1][-1] >= 10
    toyplot.html.render(c)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
def test_shared_grid_scale(layout):
    """Use a common projection and displayed ruler including the longest stem."""
    c, axes, marks = toytree.mtree([tree(1), tree(5)]).draw(
        shape=(1, 2), layout=layout, shared_axes=True, scale_bar=True
    )
    toyplot.html.render(c)
    axis = "x" if layout in ("r", "l") else "y"
    spans = [abs(a.project(axis, 1) - a.project(axis, 0)) for a in axes]
    assert spans[0] == pytest.approx(spans[1])
    for a, m in zip(axes, marks):
        ruler = a._toytree_scale_axes
        assert max(abs(v) for v in ruler._toytree_scale_spec.data_domain) == 7


def test_circular_edge_midpoints_use_center():
    """Use the layout center rather than the displaced root for radial depth."""
    t = tree(4)
    _, _, m = t.draw(layout="c", xbaseline=7, ybaseline=2)
    mids = edge_midpoints(m)
    radii = np.linalg.norm(m.ntable - m.layout_center, axis=1)
    for child, parent in m.etable:
        expected = (radii[child] + radii[parent]) / 2
        assert np.linalg.norm(mids[child] - m.layout_center) == pytest.approx(expected)


@pytest.mark.parametrize("layout", ["c", "c350-370", "c180-270"])
def test_radial_annotations_and_translated_ruler(layout):
    """Retain circular annotation centers and translated scale coordinates."""
    t = tree(3)
    c, a, m = t.draw(
        layout=layout, xbaseline=10, ybaseline=-4, tip_labels_align=True, scale_bar=True
    )
    bars = t.annotate.add_tip_bars(a, [1, 2, 3])
    np.testing.assert_allclose(bars.root_xy, [10, -4])
    t.annotate.add_tip_tiles(a, color="red")
    t.annotate.add_tip_text(a, labels="name")
    t.annotate.add_tip_markers(a)
    spec = a._toytree_scale_axes._toytree_scale_spec
    np.testing.assert_allclose(np.asarray(spec.axis_domain) - 10, spec.data_domain)
    toyplot.html.render(c)


def test_feature_mapping_keys_and_scalar_colors():
    """Preserve mapped keys and distinguish RGBA scalars from edge arrays."""
    t = tree().set_node_data(
        "group", {i: "root" if i == 4 else "crown" for i in range(5)}
    )
    c, a, m = t.draw(
        edge_colors={"feature": "dist", "cmap": "BlueRed"}, edge_widths=("dist", 1, 5)
    )
    rootmask = t.get_node_mask("R")
    mark = t.annotate.add_edge_markers(
        a, color={"feature": "group", "cmap": "Set2"}, mask=rootmask
    )
    t.annotate.add_legend_from_annotation_marker(a, mark)
    numeric = t.annotate.add_edges(
        a, color={"feature": "dist", "cmap": "BlueRed"}, mask=rootmask
    )
    t.annotate.add_color_scale_from_annotation_marker(a, numeric)
    # Four RGBA channels are a scalar color, not four parent-child colors.
    point = t.annotate.add_edge_markers(a, color=(1.0, 0.0, 0.0, 1.0), mask=rootmask)
    assert len(point.ntable) == 1
    toyplot.html.render(c)


@pytest.mark.parametrize("layout", ["r", "c", "unrooted"])
def test_hidden_stems_and_short_pies(layout):
    """Omit annotations when no visible stem or no supplied stem data exists."""
    t = tree()
    c, a, _ = t.draw(layout=layout, root_stem=False)
    assert t.annotate.add_edge_markers(a, mask=(0, 0, 1)) is None
    assert t.annotate.add_edges(a, mask=(0, 0, 1)) is None
    _, a, _ = t.draw(layout=layout)
    assert (
        t.annotate.add_edge_pie_markers(
            a, np.tile([0.3, 0.7], (t.nnodes - 1, 1)), mask=(0, 0, 1)
        )
        is None
    )
    toyplot.html.render(c)


def test_stochastic_history_does_not_invent_stem():
    """Draw only supplied histories on existing parent-child edges."""
    import pandas as pd

    t = tree()
    c, a, m = t.draw(layout="c")
    data = pd.DataFrame(
        [
            {"map_id": 0, "edge_id": n.idx, "t_start": 0, "t_end": n.dist, "state": "A"}
            for n in t[:-1]
        ]
    )
    overlay = t.annotate.add_edge_stochastic_map(a, data)
    # Only the supplied state segments; no fabricated stem history.
    assert len(overlay.xpaths) == t.nnodes - 1
    with pytest.raises(ToytreeError, match="edge_id"):
        bad = data.copy()
        bad.loc[0, "edge_id"] = t.nnodes - 1
        t.annotate.add_edge_stochastic_map(a, bad)
    toyplot.html.render(c)


def test_collapsed_crown_has_only_stem_radial_depth():
    """Do not invent positive crown lengths when the stem provides radial depth."""
    t = toytree.tree("((a:0,b:0):0,c:0);")
    t.treenode._dist = 3
    _, _, m = t.draw(layout="c")
    np.testing.assert_allclose(np.linalg.norm(m.ntable, axis=1), 3)


def test_invalid_flag_and_empty_short_styles():
    """Handle invalid flags and the empty edge array of a one-node tree."""
    t = tree()
    with pytest.raises(ToytreeError, match="Boolean"):
        t.draw(root_stem="yes")
    t = toytree.tree("a;")
    t.treenode._dist = 1
    c, a, m = t.draw(edge_colors=[], edge_widths=[])
    assert m.stem_coords is not None
    assert t.annotate.add_edges(a, color=[], mask=(0, 0, 1)) is None
    toyplot.html.render(c)
