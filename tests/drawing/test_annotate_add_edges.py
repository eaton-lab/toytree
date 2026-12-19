#!/usr/bin/env python
# ruff: noqa: D101, D102

"""Tests for annotate.add_edges."""

import re
import xml.etree.ElementTree as xml

import numpy as np
import pytest
import toyplot.html
from conftest import PytestCompat

import toytree
from toytree.drawing.src.geometry.path_edges import get_tree_edge_polylines


class TestAnnotateAddEdges(PytestCompat):
    def setUp(self):
        self.tree = toytree.rtree.unittree(ntips=8, seed=123)

    def test_add_edges_smoke(self):
        c, a, m = self.tree.draw()
        mark = self.tree.annotate.add_edges(a)
        self.assertIsNotNone(mark)

    def test_add_edges_with_mask_and_arrays(self):
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        colors = ["red"] * self.tree.nnodes
        widths = [1 + (i % 3) for i in range(self.tree.nnodes)]
        opac = [0.5] * self.tree.nnodes
        mask = self.tree.get_node_mask(
            show_tips=True, show_internal=False, show_root=False
        )
        mark = self.tree.annotate.add_edges(
            a,
            color=colors,
            width=widths,
            opacity=opac,
            mask=mask,
        )
        self.assertIsNotNone(mark)

    def test_add_edges_rooted_includes_both_root_adjacent_edges(self):
        c, a, m = self.tree.draw(layout="d")
        mark = self.tree.annotate.add_edges(a, mask=(1, 1, 1), color="red", width=3)
        self.assertIsNotNone(mark)

    def test_add_edges_circular_layout_smoke(self):
        c, a, m = self.tree.draw(layout="c", edge_type="p")
        mark = self.tree.annotate.add_edges(a, mask=(1, 1, 1), color="red", width=2)
        self.assertIsNotNone(mark)

    def test_add_edges_accepts_color_dict_format(self):
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        mark = self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color={"feature": "idx", "cmap": "BlueRed", "reverse": True},
            width=2,
        )
        self.assertIsNotNone(mark)

    def test_add_edges_accepts_stroke_linejoin(self):
        c, a, m = self.tree.draw(layout="c", edge_type="p")
        mark = self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color="red",
            width=4,
            stroke_linejoin="miter",
        )
        self.assertIsNotNone(mark)
        root = toyplot.html.render(c)
        text = xml.tostring(root, encoding="unicode")
        self.assertIn("stroke-linejoin:miter", text)

    def test_add_edges_scalar_opacity_on_group(self):
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color="red",
            width=5,
            opacity=0.3,
        )
        text = xml.tostring(toyplot.html.render(c), encoding="unicode")
        g = re.search(r'toytree-Annotation-Lines"[^>]*style="([^"]+)"', text)
        self.assertIsNotNone(g)
        self.assertIn("opacity:0.3", g.group(1))
        p = re.search(r'id="Line-0"[^>]*style="([^"]+)"', text)
        self.assertIsNotNone(p)
        self.assertNotIn("opacity:0.3", p.group(1))

    def test_add_edges_array_opacity_on_paths(self):
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        opac = np.linspace(0.1, 0.9, self.tree.nnodes)
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color="red",
            width=5,
            opacity=opac,
        )
        text = xml.tostring(toyplot.html.render(c), encoding="unicode")
        p = re.search(r'id="Line-0"[^>]*style="([^"]+)"', text)
        self.assertIsNotNone(p)
        self.assertIn("opacity:", p.group(1))

    def test_add_edges_rejects_invalid_stroke_linejoin(self):
        c, a, m = self.tree.draw(layout="d")
        with self.assertRaises(ValueError):
            self.tree.annotate.add_edges(
                a,
                mask=(1, 1, 1),
                stroke_linejoin="meter",
            )

    def test_add_edges_accepts_stroke_dasharray_str(self):
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color="red",
            stroke_dasharray="2,2",
        )
        text = xml.tostring(toyplot.html.render(c), encoding="unicode")
        self.assertIn("stroke-dasharray:2,2", text)

    def test_add_edges_accepts_stroke_dasharray_tuple(self):
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color="red",
            stroke_dasharray=(2, 2),
        )
        text = xml.tostring(toyplot.html.render(c), encoding="unicode")
        self.assertIn("stroke-dasharray:2,2", text)

    def test_add_edges_rejects_invalid_stroke_dasharray_tuple_size(self):
        c, a, m = self.tree.draw(layout="d")
        with self.assertRaises(ValueError):
            self.tree.annotate.add_edges(
                a,
                mask=(1, 1, 1),
                stroke_dasharray=(2, 2, 2),
            )

    def test_add_edges_rejects_invalid_stroke_dasharray_values(self):
        c, a, m = self.tree.draw(layout="d")
        with self.assertRaises(ValueError):
            self.tree.annotate.add_edges(
                a,
                mask=(1, 1, 1),
                stroke_dasharray=(-1, 2),
            )

    def test_add_edges_color_gradient_svg_defs_present(self):
        self.tree.pcm.simulate_discrete_trait(
            3, name="X", state_labels="ABC", inplace=True, seed=123
        )
        c, a, m = self.tree.draw(layout="c", edge_type="p")
        mark = self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color=("X", "Dark2"),
            width=6,
            opacity=0.4,
            use_color_gradient=True,
        )
        self.assertIsNotNone(mark)
        root = toyplot.html.render(c)
        text = xml.tostring(root, encoding="unicode")
        self.assertIn("<defs>", text)
        self.assertIn("<linearGradient", text)
        self.assertIn('gradientUnits="userSpaceOnUse"', text)
        self.assertIn('stroke="url(#', text)

    def test_add_edges_color_gradient_paths_oriented_root_to_tip(self):
        self.tree.pcm.simulate_discrete_trait(
            3, name="X", state_labels="ABC", inplace=True, seed=123
        )
        c, a, m = self.tree.draw(layout="c", edge_type="p")
        gmark = self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color=("X", "Dark2"),
            use_color_gradient=True,
        )
        shown_edges = m.etable[: self.tree.nnodes - 1]
        for idx, (cidx, pidx) in enumerate(shown_edges):
            xdat = gmark.xpaths[idx]
            ydat = gmark.ypaths[idx]
            cx, cy = m.ntable[cidx]
            px, py = m.ntable[pidx]
            dstart_parent = (xdat[0] - px) ** 2 + (ydat[0] - py) ** 2
            dstart_child = (xdat[0] - cx) ** 2 + (ydat[0] - cy) ** 2
            self.assertLessEqual(dstart_parent, dstart_child)

    def test_add_edges_color_gradient_with_none_color_falls_back(self):
        c, a, m = self.tree.draw(layout="d")
        mark = self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color=None,
            use_color_gradient=True,
        )
        self.assertIsNotNone(mark)
        root = toyplot.html.render(c)
        text = xml.tostring(root, encoding="unicode")
        self.assertNotIn("<linearGradient", text)
        self.assertNotIn('stroke="url(#', text)

    def test_add_edges_gradient_scalar_opacity_on_group(self):
        self.tree.pcm.simulate_discrete_trait(
            3, name="X", state_labels="ABC", inplace=True, seed=123
        )
        c, a, m = self.tree.draw(layout="c", edge_type="p")
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color=("X", "Dark2"),
            width=6,
            opacity=0.2,
            use_color_gradient=True,
        )
        root = toyplot.html.render(c)
        text = xml.tostring(root, encoding="unicode")
        self.assertIn("toytree-Annotation-GradientLines", text)
        g = re.search(r'toytree-Annotation-GradientLines"[^>]*style="([^"]*)"', text)
        self.assertIsNotNone(g)
        self.assertIn("opacity:0.2", g.group(1))
        m = re.search(r'id="GradientLine-0"[^>]*style="([^"]+)"', text)
        self.assertIsNotNone(m)
        self.assertIsNone(re.search(r'id="GradientLine-0"[^>]*\sopacity="', text))

    def test_add_edges_gradient_array_opacity_on_paths(self):
        self.tree.pcm.simulate_discrete_trait(
            3, name="X", state_labels="ABC", inplace=True, seed=123
        )
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        opac = np.linspace(0.1, 0.9, self.tree.nnodes)
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color=("X", "Dark2"),
            width=4,
            opacity=opac,
            use_color_gradient=True,
        )
        root = toyplot.html.render(c)
        text = xml.tostring(root, encoding="unicode")
        self.assertIn("GradientLine-0", text)
        self.assertIsNotNone(re.search(r'id="GradientLine-0"[^>]*\sopacity="', text))

    def test_add_edges_gradient_scalar_opacity_sets_group_opacity(self):
        self.tree.pcm.simulate_discrete_trait(
            3, name="X", state_labels="ABC", inplace=True, seed=123
        )
        c, a, m = self.tree.draw(layout="d", edge_type="p")
        self.tree.annotate.add_edges(
            a,
            mask=(1, 1, 1),
            color=("X", "Dark2"),
            width=4,
            opacity=0.25,
            use_color_gradient=True,
        )
        root = toyplot.html.render(c)
        text = xml.tostring(root, encoding="unicode")
        g = re.search(r'toytree-Annotation-GradientLines"[^>]*style="([^"]+)"', text)
        self.assertIsNotNone(g)
        self.assertIn("opacity:0.25", g.group(1))
        self.assertIsNone(re.search(r'id="GradientLine-0"[^>]*\sopacity="', text))

    def test_circular_phylogram_arc_segments_use_short_path(self):
        c, a, m = self.tree.draw(layout="c", edge_type="p")
        xpaths, ypaths, _ = get_tree_edge_polylines(a, m, space="data")
        rootx, rooty = m.ntable[-1]
        for xs, ys in zip(xpaths, ypaths):
            if xs.size < 4:
                continue
            # Arc section starts at index 1 (after child->ring segment).
            ang = np.arctan2(ys[1:] - rooty, xs[1:] - rootx)
            unwrapped = np.unwrap(ang)
            span = float(np.abs(unwrapped[-1] - unwrapped[0]))
            self.assertLessEqual(span, np.pi + 1e-6)


# Contracts shared with feature-mapped node and tip annotations.


@pytest.mark.parametrize("gradient", [False, True])
def test_edge_legend_retains_full_mapping_after_mask_and_mutation(gradient):
    """Keep legend categories and colors stable after masking and data edits."""
    tree = toytree.rtree.unittree(4, seed=2)
    tree.set_node_data(
        "regime",
        {i: "slow" if i < 4 else "fast" for i in range(tree.nnodes)},
        inplace=True,
    )
    canvas, axes, _ = tree.draw()
    mark = tree.annotate.add_edges(
        axes,
        color=("regime", ["pink", "blue"]),
        mask=(True, False, False),
        use_color_gradient=gradient,
    )
    saved = mark._color_mapping["colors"].copy()
    tree.set_node_data(
        "regime", {i: "changed" for i in range(tree.nnodes)}, inplace=True
    )
    legend = tree.annotate.add_legend_from_annotation_marker(axes, mark)
    labels = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert "fast" in labels and "slow" in labels and "changed" not in labels
    np.testing.assert_array_equal(mark._color_mapping["colors"], saved)
    assert "toytree-Annotation" in xml.tostring(
        toyplot.html.render(canvas), encoding="unicode"
    )


def test_edge_continuous_scale_and_source_ownership():
    """Support continuous scales and reject marks from another tree or axes."""
    tree = toytree.rtree.unittree(4)
    canvas, axes, _ = tree.draw()
    mark = tree.annotate.add_edges(axes, color=("idx", "BlueRed"))
    tree.annotate.add_color_scale_from_annotation_marker(axes, mark)
    with pytest.raises(ValueError, match="Continuous"):
        tree.annotate.add_legend_from_annotation_marker(axes, mark)
    other = tree.copy()
    with pytest.raises(toytree.ToytreeError, match="supplied tree"):
        other.annotate.add_edges(axes)
    _, elsewhere, _ = tree.draw()
    with pytest.raises(ValueError, match="Cartesian"):
        tree.annotate.add_color_scale_from_annotation_marker(elsewhere, mark)
    toyplot.html.render(canvas)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d", "c"])
def test_shifted_gradient_keeps_parent_to_child_orientation(layout):
    """Preserve gradient direction under large offsets in every layout."""
    tree = toytree.rtree.unittree(4)
    _, axes, drawing = tree.draw(layout=layout)
    shift = np.array([100.0, -100.0])
    mark = tree.annotate.add_edges(
        axes,
        color=("idx", "BlueRed"),
        use_color_gradient=True,
        xshift=shift[0],
        yshift=shift[1],
    )
    for i, (child, parent) in enumerate(drawing.etable[: tree.nnodes - 1]):
        np.testing.assert_allclose(
            [mark.xpaths[i][0], mark.ypaths[i][0]], drawing.ntable[parent] + shift
        )
        np.testing.assert_allclose(
            [mark.xpaths[i][-1], mark.ypaths[i][-1]], drawing.ntable[child] + shift
        )


def test_edge_length_arrays_and_empty_mask():
    """Align edge arrays and report unrendered or unlabeled sources clearly."""
    tree = toytree.rtree.unittree(4)
    canvas, axes, _ = tree.draw()
    count = tree.nnodes - 1
    show = np.arange(count) % 2 == 0
    widths = np.arange(count, dtype=float)
    mark = tree.annotate.add_edges(
        axes,
        color=["red"] * count,
        width=widths,
        opacity=np.full(count, 0.3),
        mask=show,
    )
    np.testing.assert_array_equal(mark.widths, widths[show])
    assert len(mark.xpaths) == show.sum()
    assert tree.annotate.add_edges(axes, mask=True) is None
    with pytest.raises(ValueError, match="root"):
        tree.annotate.add_edges(axes, color=["red"] * count, use_color_gradient=True)
    with pytest.raises(ValueError, match="mapping"):
        tree.annotate.add_legend_from_annotation_marker(axes, mark)
    toyplot.html.render(canvas)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"width": -1},
        {"width": np.nan},
        {"width": np.inf},
        {"width": True},
        {"width": []},
        {"width": [[1, 2]]},
        {"opacity": -0.1},
        {"opacity": 1.1},
        {"opacity": [np.nan]},
        {"opacity": True},
        {"opacity": np.inf},
        {"xshift": np.inf},
        {"yshift": False},
        {"use_color_gradient": "yes"},
        {"mask": (True,)},
        {"mask": [1, 0]},
        {"stroke_linecap": []},
        {"stroke_linejoin": {}},
        {"stroke_dasharray": "-1,2"},
        {"stroke_dasharray": "nan,2"},
        {"stroke_dasharray": "bad"},
    ],
)
def test_invalid_edge_controls_fail_before_adding_a_mark(kwargs):
    """Reject invalid controls without partially mutating the drawing."""
    tree = toytree.rtree.unittree(4)
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises(ValueError):
        tree.annotate.add_edges(axes, **kwargs)
    assert axes._scenegraph.targets(axes, "render") == before
