"""Regression contracts for shared annotation ownership and validation."""

import importlib.util

import numpy as np
import pytest
import toyplot.svg

import toytree
from toytree.annotate.src._shared.checks import get_last_toytree_mark_for_tree
from toytree.utils import ToytreeError


@pytest.mark.parametrize(
    "method,kwargs",
    [
        ("add_tip_tiles", {"depth": 20}),
        ("add_tip_bars", {"data": np.arange(6)}),
        ("add_tip_paths", {"spans": np.arange(6)}),
        ("add_tip_text", {}),
    ],
)
def test_tracks_reject_wrong_tree_without_changing_axes(method, kwargs):
    tree = toytree.rtree.unittree(6, seed=1)
    _, axes, _ = tree.draw()
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises(ToytreeError, match="supplied tree"):
        getattr(tree.copy().annotate, method)(axes, **kwargs)
    assert list(axes._scenegraph.targets(axes, "render")) == before


def test_tree_selection_latest_identity_and_legacy_fallback():
    tree = toytree.rtree.unittree(6, seed=1)
    _, axes, old = tree.draw()
    _, _, latest = tree.draw(axes=axes)
    tree.copy().draw(axes=axes)
    assert get_last_toytree_mark_for_tree(axes, tree) is latest
    _, single, legacy = tree.draw()
    del legacy._toytree_source_tree
    assert get_last_toytree_mark_for_tree(single, tree) is legacy
    with pytest.raises(ToytreeError, match="nodes"):
        get_last_toytree_mark_for_tree(single, toytree.rtree.unittree(4))
    del old._toytree_source_tree
    del latest._toytree_source_tree
    with pytest.raises(ToytreeError, match="ambiguous"):
        get_last_toytree_mark_for_tree(axes, tree)


@pytest.mark.parametrize("method", ["add_tip_tiles", "add_tip_bars", "add_tip_paths"])
@pytest.mark.parametrize(
    "kwargs",
    [
        {"mask": np.ones((2, 3), dtype=bool)},
        {"opacity": -0.1},
        {"opacity": 1.1},
        {"opacity": np.full(6, np.nan)},
        {"opacity": np.full(6, 1.1)},
        {"style": {"stroke_width": -1}},
    ],
)
def test_invalid_track_inputs_are_atomic(method, kwargs):
    tree = toytree.rtree.unittree(6, seed=1)
    canvas, axes, _ = tree.draw()
    toyplot.svg.render(canvas)
    before = list(axes._scenegraph.targets(axes, "render"))
    with pytest.raises((ToytreeError, ValueError)):
        getattr(tree.annotate, method)(axes, **kwargs)
    assert list(axes._scenegraph.targets(axes, "render")) == before


def test_tiles_added_after_render_refresh_bounds_and_keep_geometry_owned():
    tree = toytree.rtree.unittree(6, seed=1)
    canvas, axes, tree_mark = tree.draw(width=450, height=400)
    toyplot.svg.render(canvas)
    before = np.asarray(axes.project("x", tree_mark.ntable[:, 0])).copy()
    track = tree.annotate.add_tip_tiles(axes, depth=120, offset=30)
    assert axes._finalized is None
    toyplot.svg.render(canvas)
    after = np.asarray(axes.project("x", tree_mark.ntable[:, 0]))
    assert not np.array_equal(before, after)
    assert not np.shares_memory(track.ntable, tree_mark.ttable)


@pytest.mark.parametrize(
    "method,argument", [("add_tip_bars", "data"), ("add_tip_paths", "spans")]
)
def test_tip_track_arrays_are_owned(method, argument):
    tree = toytree.rtree.unittree(6, seed=1)
    _, axes, _ = tree.draw()
    values = np.arange(6, dtype=float)
    opacity = np.full(6, 0.5)
    mark = getattr(tree.annotate, method)(axes, **{argument: values}, opacity=opacity)
    values[:] = 99
    opacity[:] = 0
    np.testing.assert_array_equal(
        mark.values if argument == "data" else mark.spans, np.arange(6)
    )
    np.testing.assert_array_equal(mark.opacity, np.full(6, 0.5))


def test_removed_style_namespace():
    assert importlib.util.find_spec("toytree.style") is None


def test_unknown_hover_feature_raises_explicit_error():
    with pytest.raises(ToytreeError, match="not in tree"):
        toytree.rtree.unittree(4).draw(node_hover="unknown-feature")
