"""Tip symbols retain alignment overrides, color keys, and valid controls."""

import numpy as np
import pytest
import toyplot.html

import toytree
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Provide unequal tip depths and two tip categories."""
    tree = toytree.tree("((a:1,b:2):1,(c:0.5,d:2.5):0.5);")
    return tree.set_node_data("group", {"a": "A", "b": "A", "c": "B", "d": "B"})


@pytest.mark.parametrize("layout", ["r", "l", "u", "d", "c"])
def test_alignment_override_uses_actual_endpoints(tree, layout):
    """Explicit False overrides already aligned tip-label coordinates."""
    canvas, axes, drawing = tree.draw(
        layout=layout,
        tip_labels_align=True,
        xbaseline=3,
        ybaseline=4,
    )
    original = drawing.ntable.copy()
    mark = tree.annotate.add_tip_markers(axes, align=False)
    np.testing.assert_allclose(mark.ntable, drawing.ntable[: tree.ntips])
    aligned = tree.annotate.add_tip_markers(axes, align=True)
    inherited = tree.annotate.add_tip_markers(axes)
    np.testing.assert_allclose(inherited.ntable, aligned.ntable)
    if layout == "c":
        distances = np.linalg.norm(aligned.ntable - drawing.ntable[-1], axis=1)
        assert np.ptp(distances) < 1e-10
    else:
        depth = 0 if layout in "rl" else 1
        assert np.ptp(aligned.ntable[:, depth]) < 1e-10
    np.testing.assert_array_equal(drawing.ntable, original)
    toyplot.html.render(canvas)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"mask": np.ones((1, 4), dtype=bool)},
        {"mask": [1] * 4},
        {"mask": (True,)},
        {"mask": (2, 0, 0)},
        {"opacity": np.nan},
        {"opacity": -1},
        {"opacity": 1.1},
        {"size": -1},
        {"size": np.inf},
        {"size": True},
        {"size": [[2] * 4]},
        {"xshift": np.inf},
        {"yshift": True},
        {"align": "yes"},
        {"style": []},
        {"style": {"stroke-width": -1}},
    ],
)
def test_invalid_inputs_do_not_add_marks(tree, kwargs):
    """Reject malformed arrays and nonfinite controls before touching axes."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ToytreeError, ValueError, TypeError)):
        tree.annotate.add_tip_markers(axes, **kwargs)
    assert axes._scenegraph.targets(axes, "render") == before


def test_empty_mask_and_hidden_values(tree):
    """Hide all tips without creating a mark, but still validate the inputs."""
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    assert tree.annotate.add_tip_markers(axes, mask=np.bool_(False)) is None
    assert axes._scenegraph.targets(axes, "render") == before
    with pytest.raises(ToytreeError):
        tree.annotate.add_tip_markers(axes, mask=False, size=np.nan)


def test_categorical_key_preserves_full_tip_mapping(tree):
    """A masked legend retains original categories when data later change."""
    canvas, axes, _ = tree.draw()
    mark = tree.annotate.add_tip_markers(
        axes,
        color=("group", "Set2"),
        mask=tree.get_tip_mask("a"),
    )
    tree.set_node_data("group", {i: "new" for i in range(tree.ntips)}, inplace=True)
    legend = tree.annotate.add_legend_from_annotation_marker(axes, mark)
    names = [p[1][2] for p in legend.primitives if p[0] == "text"]
    assert "A" in names and "B" in names and "new" not in names
    toyplot.html.render(canvas)


def test_continuous_keys_and_source_ownership(tree):
    """Continuous scales work and annotations reject a different source tree."""
    canvas, axes, _ = tree.draw()
    mark = tree.annotate.add_tip_markers(axes, color=("dist", "BlueRed"))
    tree.annotate.add_color_scale_from_annotation_marker(axes, mark)
    with pytest.raises(ToytreeError, match="supplied tree"):
        tree.copy().annotate.add_tip_markers(axes)
    toyplot.html.render(canvas)


def test_render_cache_and_caller_style(tree):
    """Annotations added after rendering invalidate geometry without editing styles."""
    canvas, axes, _ = tree.draw()
    toyplot.html.render(canvas)
    style = {"stroke": "white", "stroke-width": 2}
    tree.annotate.add_tip_markers(axes, style=style)
    assert axes._finalized is None
    assert style == {"stroke": "white", "stroke-width": 2}
    toyplot.html.render(canvas)


def test_unrooted_alignment_error(tree):
    """Unrooted tip markers use endpoints and refuse undefined alignment."""
    canvas, axes, drawing = tree.draw(layout="unrooted")
    mark = tree.annotate.add_tip_markers(axes, align=False)
    np.testing.assert_array_equal(mark.ntable, drawing.ntable[: tree.ntips])
    with pytest.raises(ToytreeError, match="align=False"):
        tree.annotate.add_tip_markers(axes, align=True)
    toyplot.html.render(canvas)
