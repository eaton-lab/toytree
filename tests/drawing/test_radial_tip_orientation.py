"""Regression checks for readable radial labels and their fitted bounds."""

import re

import numpy as np
import pytest
import toyplot.html
import toyplot.text

import toytree
from toytree.drawing.src.geometry._tip_orientation import radial_tip_orientation
from toytree.drawing.src.marks.mark_toytree import set_tip_label_extents
from toytree.layout.src.layout_unrooted import _get_tip_label_angles
from toytree.utils import ToytreeError


@pytest.mark.parametrize("turn", [-720, -360, 0, 360, 720])
def test_quadrants_and_vertical_boundaries(turn):
    """Equivalent angle encodings must give identical orientation and anchors."""
    directions = np.array([0, 45, 90, 135, 180, 225, 270, 315]) + turn
    before = directions.copy()
    angles, flips = radial_tip_orientation(directions)
    np.testing.assert_allclose(angles, [0, 45, 90, -45, 0, 45, -90, -45])
    np.testing.assert_array_equal(
        flips, [False, False, False, True, True, True, False, False]
    )
    np.testing.assert_array_equal(directions, before)


def test_outgroup_svg_reads_toward_tip():
    """The lower-left label ends outside its tip and uses a readable rotation."""
    tree = toytree.tree("((a:1,b:1):1,c:2,outgroup:3);")
    canvas, _, _ = tree.draw(layout="unrooted")
    root = toyplot.html.render(canvas)
    group = next(
        g
        for g in root.findall('.//*[@class="toytree-TipLabel"]')
        if "".join(g.itertext()) == "outgroup"
    )
    assert "rotate(-45)" in group.attrib["transform"]
    text = group.find("text")
    assert float(text.attrib["x"]) < -15


@pytest.mark.parametrize("layout", ["unrooted", "c"])
def test_radial_render_extents_and_annotations_agree(layout):
    """Long labels use the same angles, anchors, and gaps at all three layers."""
    tree = toytree.tree("((a:1,b:1):1,c:2,outgroup:3);")
    labels = ["long_radial_label_" + str(i) for i in range(4)]
    angles = np.array([-135, 135, 450, 675.0])
    canvas, axes, mark = tree.draw(
        layout=layout,
        tip_labels=labels,
        tip_labels_angles=angles,
        tip_labels_style={"anchor-shift": 23},
    )
    expected_angles = [45, -45, 90, -45]
    expected_flip = [True, True, False, False]
    bounds = set_tip_label_extents(mark, [np.zeros(tree.nnodes) for _ in range(4)])
    annotation = tree.annotate.add_tip_text(
        axes,
        labels=labels,
        angle=angles,
        offset_depth=23,
    )
    np.testing.assert_allclose(annotation.angles, expected_angles)
    rendered = toyplot.html.render(canvas)
    groups = rendered.findall('.//*[@class="toytree-TipLabel"]')
    for idx, (angle, flip) in enumerate(zip(expected_angles, expected_flip)):
        style = mark.tip_labels_style.copy()
        style["text-anchor"] = "end" if flip else style["text-anchor"]
        style["-toyplot-anchor-shift"] = -23 if flip else 23
        expected = toyplot.text.extents([labels[idx]], [angle], style)
        for dim in range(4):
            bound = (
                min(0, expected[dim][0]) if dim in (0, 2) else max(0, expected[dim][0])
            )
            assert bounds[dim][idx] == pytest.approx(bound)
        rotation = float(
            re.search(r"rotate\(([^)]+)\)", groups[idx].attrib["transform"])[1]
        )
        assert rotation == pytest.approx(-angle)


@pytest.mark.parametrize(
    "newick",
    [
        "a;",
        "(a:1,b:1);",
        "(a:1,b:2,c:3,d:4,e:5);",
        "((a:0,b:0):0,c:0,d:0);",
        "((a:0,b:0):0,c:0,d:0,e:0);",
        "((a:1,b:2):0,(c:0,d:1):2);",
    ],
)
def test_small_and_degenerate_trees(newick):
    """Degenerate geometry remains finite and does not mutate the tree."""
    tree = toytree.tree(newick)
    before = tree.write()
    canvas, _, mark = tree.draw(layout="unrooted")
    assert np.isfinite(mark.ntable).all()
    assert np.isfinite(mark.tip_labels_angles).all()
    toyplot.html.render(canvas)
    assert tree.write() == before


@pytest.mark.parametrize("bad", [-1, np.nan, np.inf])
def test_invalid_lengths_and_unit_edge_override(bad):
    """Cladograms ignore invalid stored lengths; metric layouts reject them."""
    tree = toytree.tree("((a:1,b:2):1,c:3,d:4);")
    tree[0]._dist = bad
    with pytest.raises(ToytreeError, match="finite, non-negative"):
        tree.draw(layout="unrooted")
    _, _, mark = tree.draw(layout="unrooted", use_edge_lengths=False)
    assert np.isfinite(mark.ntable).all()
    assert tree[0].dist == bad or np.isnan(tree[0].dist)


def test_coincident_ancestor_fallback():
    """Collapsed nearby ancestors defer to a more distant direction."""
    tree = toytree.tree("(((a,b),c),d);")
    coords = np.zeros((tree.nnodes, 2))
    coords[tree.treenode.idx] = [1, 1]
    angles = _get_tip_label_angles(tree, coords)
    assert angles[0] == pytest.approx(-135)
