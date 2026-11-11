"""Shared feature colors across drawing, annotations, keys, and figure replay."""

import warnings

import numpy as np
import pytest
import toyplot.svg

import toytree
from toytree.cli.cli_figure import execute_spec, make_spec
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Return categorical color-name states and numeric observations."""
    result = toytree.tree("((a:1,b:1):1,c:2);")
    result = result.set_node_data(
        "group",
        {0: "red", 1: "blue", 2: "red"},
        default="blue",
        metadata={"type": "categorical", "state_labels": ["blue", "red", "green"]},
    )
    return result.set_node_data("x", list(range(result.nnodes)))


@pytest.mark.parametrize("option", ["node_colors", "edge_colors", "tip_labels_colors"])
def test_bare_categorical_color_names(tree, option):
    """Declared color-name states are mapped rather than interpreted as CSS."""
    _, _, mark = tree.draw(**{option: "group"})
    expected = tree.get_color_mapped_feature(
        "group", tips_only=option == "tip_labels_colors"
    )
    np.testing.assert_array_equal(getattr(mark, option), expected)
    _, _, explicit = tree.draw(**{option: ("group",)})
    np.testing.assert_array_equal(getattr(mark, option), getattr(explicit, option))


@pytest.mark.parametrize("bad", [(), ("x", "Spectral", 0, 4, None, True), ("", "Set2")])
def test_mapping_tuple_shape(tree, bad):
    """Reject malformed tuples instead of ignoring arguments."""
    with pytest.raises(ToytreeError):
        tree.draw(node_colors=bad)
    _, axes, _ = tree.draw()
    with pytest.raises(ToytreeError):
        tree.annotate.add_node_markers(axes, color=bad)


def test_bare_probability_and_undeclared_literal_colors(tree):
    """Reject probability vectors but retain undeclared literal CSS values."""
    tree = tree.set_node_data(
        "prob",
        {i: (0.2, 0.8) for i in range(tree.nnodes)},
        metadata={"type": "probabilities", "state_labels": ["a", "b"]},
    )
    with pytest.raises(ToytreeError, match="probability"):
        tree.draw(node_colors="prob")
    tree = tree.set_node_data("paint", ["red"] * tree.nnodes)
    _, _, mark = tree.draw(node_colors="paint")
    np.testing.assert_array_equal(
        mark.node_colors, np.repeat(toytree.color.ToyColor("red"), tree.nnodes)
    )


@pytest.mark.parametrize(
    "method", ["add_node_markers", "add_tip_tiles", "add_edges", "add_tip_text"]
)
def test_mask_snapshot_legend_and_scalar_extraction(tree, method):
    """Keys retain all categories, even after masking and subsequent data edits."""
    canvas, axes, _ = tree.draw()
    kwargs = {"mask": [True] + [False] * (tree.nnodes - 1)}
    if method in {"add_tip_tiles", "add_tip_text"}:
        kwargs["mask"] = [True, False, False]
    mark = getattr(tree.annotate, method)(axes, color="group", **kwargs)
    metadata = mark._color_mapping
    assert list(metadata["categories"]) == ["blue", "red", "green"]
    colors = metadata["category_colors"].copy()
    tree[0].group = "green"
    legend = tree.annotate.add_legend_from_annotation_marker(axes, mark)
    np.testing.assert_array_equal(metadata["category_colors"], colors)
    assert [p[1][2] for p in legend.primitives if p[0] == "text"][:3] == [
        "blue",
        "red",
        "green",
    ]
    toyplot.svg.render(canvas)


@pytest.mark.parametrize("layout", ["r", "c", "un"])
def test_spec_replay_and_shared_mapping(tree, layout):
    """Declarative snapshots retain interpretation, values, and category order."""
    arguments = {
        "layout": layout,
        "node_colors": {"feature": "x", "cmap": "Blackbody"},
        "edge_colors": {"feature": "group", "cmap": "Set2"},
    }
    spec = make_spec(tree, arguments)
    spec["layers"] = [
        {
            "id": "groups",
            "method": "node-markers",
            "arguments": {"color": {"feature": "group", "cmap": "Set2"}},
        },
        {
            "id": "key",
            "method": "legend",
            "source": "groups",
            "arguments": {"side": "right"},
        },
    ]
    canvas, _, mark, marks = execute_spec(spec)
    _, _, direct = tree.draw(
        layout=layout, node_colors=("x", "Blackbody"), edge_colors=("group", "Set2")
    )
    np.testing.assert_array_equal(mark.node_colors, direct.node_colors)
    np.testing.assert_array_equal(mark.edge_colors, direct.edge_colors)
    assert list(marks["groups"]._color_mapping["categories"]) == [
        "blue",
        "red",
        "green",
    ]
    toyplot.svg.render(canvas)


def test_continuous_reverse_scale_and_extreme_bounds(tree):
    """A key shares the source's stable normalized curve and measurement units."""
    tree = tree.set_node_data("extreme", {0: -1e308, 1: 0.0, 2: 1e308})
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        canvas, axes, _ = tree.draw()
        source = tree.annotate.add_tip_tiles(
            axes, color={"feature": "extreme", "cmap": "Blackbody", "reverse": True}
        )
        key = tree.annotate.add_color_scale_from_annotation_marker(axes, source)
        assert np.isfinite(key.ticks).all()
        np.testing.assert_array_equal(
            key.colormap.colors([-1e308, 0, 1e308]), source._color_mapping["colors"]
        )
        toyplot.svg.render(canvas)


def test_unrepresentable_scale_rejected_without_corrupting_source(tree):
    """Adjacent large integers remain distinct colors, but need rescaling for ticks."""
    tree = tree.set_node_data("huge", {0: 2**60, 1: 2**60 + 1, 2: 2**60 + 2})
    _, axes, _ = tree.draw()
    source = tree.annotate.add_tip_tiles(axes, color=("huge", "Spectral"))
    before = source._color_mapping["colors"].copy()
    with pytest.raises(ValueError, match="precision|represented"):
        tree.annotate.add_color_scale_from_annotation_marker(axes, source)
    np.testing.assert_array_equal(before, source._color_mapping["colors"])


def test_multitree_domains_follow_members(tree):
    """Collection drawing uses each member's declared categories consistently."""
    other = tree.copy()
    other[0].group = "green"
    canvas, _, marks = toytree.mtree([tree, other]).draw(node_colors=("group", "Set2"))
    for source, mark in zip([tree, other], marks):
        np.testing.assert_array_equal(
            mark.node_colors, source.get_color_mapped_feature("group", "Set2")
        )
    toyplot.svg.render(canvas)


@pytest.mark.parametrize(
    "low, high", [(1.0, np.nextafter(1.0, 2.0)), (0.0, np.nextafter(0.0, 1.0))]
)
def test_scale_sampling_between_adjacent_floats(tree, low, high):
    """A ramp samples the curve smoothly even when measurements cannot do so."""
    canvas, axes, _ = tree.draw()
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        key = tree.annotate.add_color_scale(axes, low, high)
        ramp = next(p[3] for p in key.primitives if p[0] == "gradient")
        expected = toytree.data.get_color_mapped_values(np.linspace(0.0, 1.0, 256))
        np.testing.assert_allclose(
            np.column_stack([ramp[c] for c in "rgba"]),
            np.column_stack([expected[c] for c in "rgba"]),
            atol=2e-15,
            rtol=0,
        )
        labels = [p[1][2] for p in key.primitives if p[0] == "text"]
        assert len(set(labels)) == len(labels)
        toyplot.svg.render(canvas)


def test_state_labels_without_type_override_literal_detection(tree):
    """State declarations have the same interpretation across helper and drawing."""
    source = tree.set_node_data(
        "states", ["red"] * tree.nnodes, metadata={"state_labels": ["red", "blue"]}
    )
    _, _, mark = source.draw(node_colors="states")
    np.testing.assert_array_equal(
        mark.node_colors, source.get_color_mapped_feature("states")
    )


def test_spec_creation_rejects_probability_and_mixed_color_features(tree):
    """Declarative validation uses the same rules before specification publication."""
    invalid = tree.set_node_data("mixed", {0: 1, 1: "1"})
    with pytest.raises(ToytreeError, match="mix"):
        make_spec(invalid, {"node_colors": {"feature": "mixed", "cmap": "Spectral"}})
    invalid = tree.set_node_data(
        "probabilities",
        {0: (0.5, 0.5)},
        metadata={"type": "probabilities", "state_labels": ["a", "b"]},
    )
    with pytest.raises(ToytreeError, match="pie markers"):
        make_spec(invalid, {"node_colors": "probabilities"})
