"""Tile headings follow annotation geometry and participate in canvas fitting."""

import numpy as np
import pytest
import toyplot.html

import toytree


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
@pytest.mark.parametrize("angle", [None, 35])
def test_heading_geometry_and_fit(layout, angle):
    """Rotated headings stay outside the strip and inside the canvas."""
    tree = toytree.rtree.unittree(8, seed=2)
    canvas, axes, _ = tree.draw(layout=layout, width=500, height=450)
    mask = np.array([False, True, True, True, True, True, True, False])
    mark = tree.annotate.add_tip_tiles(
        axes,
        offset=30,
        depth=24,
        mask=mask,
        label="Performance",
        label_angle=angle,
        label_gap=10,
        label_style={"font-size": 18},
    )
    root = toyplot.html.render(canvas)
    assert len(root.findall('.//*[@class="toytree-Annotation-TileLabel"]')) == 1
    anchor, shift, bounds = mark.label_geometry()
    x = float(axes.project("x", anchor[0])) + shift[0]
    y = float(axes.project("y", anchor[1])) + shift[1]
    assert x + bounds[0] >= 0
    assert x + bounds[1] <= 500
    assert y + bounds[2] >= 0
    assert y + bounds[3] <= 450
    if layout in ["r", "l"]:
        assert y + bounds[3] == pytest.approx(min(mark.slot_min) - 10)
    else:
        assert x + bounds[1] == pytest.approx(min(mark.slot_min) - 10)
    # Mutations to pixel geometry and re-rendering cannot detach the heading.
    mark.offset += 8
    mark.depth += 6
    new_anchor, new_shift, _ = mark.label_geometry()
    np.testing.assert_array_equal(new_anchor, anchor)
    depth_axis = 0 if layout in ["r", "l"] else 1
    assert abs(new_shift[depth_axis] - shift[depth_axis]) == pytest.approx(11)


def test_masked_and_unlabeled_columns_have_no_heading():
    """Empty strips and legacy calls do not render extra text."""
    tree = toytree.rtree.unittree(5, seed=1)
    c, a, _ = tree.draw()
    tree.annotate.add_tip_tiles(a, label="Hidden", mask=False)
    tree.annotate.add_tip_tiles(a)
    assert not toyplot.html.render(c).findall(
        './/*[@class="toytree-Annotation-TileLabel"]'
    )


@pytest.mark.parametrize(
    "kwargs",
    [
        {"label": True},
        {"label": "x", "label_gap": -1},
        {"label": "x", "label_angle": np.nan},
        {"label": "x", "label_style": []},
    ],
)
def test_invalid_label_options_leave_axes_unchanged(kwargs):
    """Reject invalid inputs before adding a mark."""
    tree = toytree.rtree.unittree(5, seed=1)
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ValueError, TypeError, toytree.ToytreeError)):
        tree.annotate.add_tip_tiles(axes, **kwargs)
    assert list(axes._scenegraph.targets(axes, "render")) == before


def test_circular_label_error_and_unlabeled_compatibility():
    """Circular tiles retain existing behavior unless a heading is requested."""
    tree = toytree.rtree.unittree(5, seed=1)
    canvas, axes, _ = tree.draw(layout="c")
    with pytest.raises(toytree.ToytreeError, match="rectangular"):
        tree.annotate.add_tip_tiles(axes, label="x")
    tree.annotate.add_tip_tiles(axes)
    toyplot.html.render(canvas)


def test_shared_dictionary_domain_and_colorbar():
    """Different traits share identical mappings when limits are explicit."""
    tree = toytree.rtree.unittree(5, seed=1)
    tree.set_node_data("x", dict(enumerate([-2, -1, 0, 1, 2])), inplace=True)
    tree.set_node_data("y", dict(enumerate([-4, -1, 0, 1, 4])), inplace=True)
    canvas, axes, _ = tree.draw()
    marks = [
        tree.annotate.add_tip_tiles(
            axes,
            color={
                "feature": name,
                "cmap": "BlueRed",
                "domain_min": -4,
                "domain_max": 4,
            },
            offset=30 + 25 * i,
            depth=20,
            label=name,
        )
        for i, name in enumerate(["x", "y"])
    ]
    np.testing.assert_array_equal(marks[0].colors[1:4], marks[1].colors[1:4])
    tree.annotate.add_color_scale_from_annotation_marker(
        axes,
        marks[1],
        side="bottom",
        label="Trait value",
        ticks=[-4, 0, 4],
    )
    root = toyplot.html.render(canvas)
    assert "Trait value" in "".join(root.itertext())
