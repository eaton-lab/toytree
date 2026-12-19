"""Independent edge labels, root support policy, geometry, and figure fitting."""

import inspect

import numpy as np
import pandas as pd
import pytest
import toyplot.html
import toyplot.text

import toytree
from toytree.core.style_base import TreeStyle
from toytree.drawing.src.axes.lifecycle import TOYTREE_CARTESIAN_FIT_PX_TOL
from toytree.utils import ToytreeError


def support_tree():
    """Return two internal root children with equal support but unequal lengths."""
    return toytree.tree("((a:1,b:1)90:2,(c:1,d:1)90:3);")


def edge_text(canvas):
    """Read rendered edge-label groups rather than inferred node counts."""
    root = toyplot.html.render(canvas)
    return root.findall(".//g[@class='toytree-EdgeLabel']")


def test_node_and_edge_labels_are_independent():
    """Hiding nodes must not hide edges, and label styles must not leak."""
    tree = support_tree()
    style = {"fill": "red", "font-size": 18, "baseline-shift": 9}
    canvas, _, mark = tree.draw(
        node_mask=True,
        node_labels=True,
        node_sizes=12,
        edge_labels=("support", "{:.0f}"),
        edge_labels_style=style,
    )
    assert ["".join(g.itertext()) for g in edge_text(canvas)] == ["90"]
    assert not toyplot.html.render(canvas).findall(".//g[@class='toytree-NodeLabel']")
    assert mark.node_labels_style["font-size"] != mark.edge_labels_style["font-size"]
    assert style == {"fill": "red", "font-size": 18, "baseline-shift": 9}
    canvas, _, _ = tree.draw(node_labels=True, edge_labels=True)
    root = toyplot.html.render(canvas)
    assert len(root.findall(".//g[@class='toytree-NodeLabel']")) == 3
    assert len(edge_text(canvas)) == 2


@pytest.mark.parametrize(
    "labels", ["support", ("support", "{:.0f}"), ("support", round, 1)]
)
@pytest.mark.parametrize(
    "mask,count", [(None, 1), (False, 2), (True, 0), ((0, 1, 0), 2)]
)
def test_support_policy_matches_annotations(labels, mask, count):
    """Implicit support selection collapses the root split; explicit masks win."""
    tree = support_tree()
    canvas, axes, mark = tree.draw(edge_labels=labels, edge_mask=mask)
    assert len(edge_text(canvas)) == count
    assert np.flatnonzero(mark.edge_mask).tolist() == (
        [4] if mask is None else ([4, 5] if count else [])
    )
    annotation = tree.annotate.add_edge_labels(axes, labels=labels, mask=mask)
    if count:
        assert list(annotation._table["text"]) == list(mark.edge_labels[mark.edge_mask])
    else:
        assert annotation is None


def test_support_policy_preserves_distinct_values_and_other_features():
    """Compare raw support before formatting and never collapse other features."""
    tree = support_tree().set_node_data("support", {4: 90.1, 5: 90.2})
    for labels in [("support", "{:.0f}"), "dist", "idx", [""] * 4 + ["90", "90"]]:
        canvas, _, _ = tree.draw(edge_labels=labels)
        assert len(edge_text(canvas)) == 2
    tree = tree.set_node_data("custom", {4: 90, 5: 90}, edge=True)
    canvas, _, _ = tree.draw(edge_labels="custom")
    assert len(edge_text(canvas)) == 2


def test_outgroup_and_multifurcating_roots():
    """Do not hide the only selected root child or collapse multifurcations."""
    for newick, expected in [
        ("(a:1,(b:1,c:1)90:1);", 1),
        ("((a,b)90,(c,d)90,(e,f)90);", 3),
    ]:
        tree = toytree.tree(newick)
        tree = tree.set_node_data(
            "support", {n.idx: 90 for n in tree.treenode.children}
        )
        canvas, _, _ = tree.draw(edge_labels="support")
        assert len(edge_text(canvas)) == expected


@pytest.mark.parametrize("full", [False, True])
def test_explicit_arrays_and_mask_selection(full):
    """Both vector lengths select child edges and never trigger deduplication."""
    tree = support_tree()
    n = tree.nnodes if full else tree.nnodes - 1
    values = np.arange(n)
    show = np.zeros(n, dtype=bool)
    show[5] = True
    canvas, axes, mark = tree.draw(edge_labels=values, edge_mask=show)
    assert ["".join(g.itertext()) for g in edge_text(canvas)] == ["5"]
    annotation = tree.annotate.add_edge_labels(axes, labels="support", mask=show)
    assert list(annotation._table["text"]) == ["90"]
    assert len(mark.edge_labels) == tree.nnodes
    assert not mark.edge_mask[-1]


@pytest.mark.parametrize("missing", [None, np.nan, pd.NA])
def test_missing_values_are_blank_before_callable_formatting(missing):
    """Missing data should never reach user formatters, including the root."""
    tree = support_tree()
    values = [missing] * tree.nnodes
    values[4] = 7
    tree = tree.set_node_data("metric", values)
    seen = []

    def format_value(value, prefix):
        seen.append(value)
        return prefix + str(int(value))

    canvas, axes, mark = tree.draw(edge_labels=("metric", format_value, "v"))
    assert seen == [7]
    assert mark.edge_labels[4] == "v7"
    annotation = tree.annotate.add_edge_labels(
        axes, labels=("metric", format_value, "v")
    )
    assert list(annotation._table["text"]) == ["v7"]
    assert seen == [7, 7]
    assert len(edge_text(canvas)) == 1


@pytest.mark.parametrize(
    "kwargs",
    [
        {"edge_labels": [1, 2]},
        {"edge_labels": np.zeros((7, 1))},
        {"edge_labels": 42},
        {"edge_labels": ("support", 42)},
        {"edge_mask": [0, 1, 0, 1, 0, 1]},
        {"edge_mask": np.ones(3, dtype=bool)},
        {"edge_mask": (True, False)},
        {"edge_labels_style": {"unsupported": 1}},
    ],
)
def test_invalid_edge_label_arguments(kwargs):
    """Reject malformed values, masks, and style keys before rendering."""
    with pytest.raises(ToytreeError):
        support_tree().draw(**kwargs)


@pytest.mark.parametrize(
    "layout,edge_type",
    [
        ("r", "p"),
        ("l", "c"),
        ("u", "b"),
        ("d", "p"),
        ("c", "p"),
        ("c30-220", "b"),
        ("unrooted", "c"),
    ],
)
def test_midpoints_and_stem_geometry(layout, edge_type):
    """Draw and annotation place labels at the same geometry-aware anchors."""
    tree = support_tree()
    tree.treenode._dist = 2
    canvas, axes, mark = tree.draw(
        layout=layout,
        edge_type=edge_type,
        edge_labels=True,
        edge_mask=False,
        xbaseline=3,
        ybaseline=4,
    )
    coords, labels = mark.get_edge_label_data()
    assert len(labels) == tree.nnodes - 1
    if layout == "r":
        expected = [
            [(mark.ntable[c, 0] + mark.ntable[p, 0]) / 2, mark.ntable[c, 1]]
            for c, p in mark.etable
        ]
        # etable is not required to be in child-index order.
        expected = np.asarray(expected)[np.argsort(mark.etable[:, 0])]
        np.testing.assert_allclose(coords, expected)
    annotation = tree.annotate.add_edge_labels(axes, labels=True, mask=False)
    np.testing.assert_allclose(annotation._table["x"], coords[:, 0])
    np.testing.assert_allclose(annotation._table["y"], coords[:, 1])
    assert len(edge_text(canvas)) == tree.nnodes - 1
    canvas, _, mark = tree.draw(
        layout=layout, edge_type=edge_type, edge_labels=True, edge_mask=(0, 0, 1)
    )
    coords, labels = mark.get_edge_label_data()
    if layout == "unrooted":
        assert len(labels) == 0
    else:
        np.testing.assert_allclose(coords, [mark.stem_coords.mean(axis=0)])
        assert list(labels) == [str(tree.nnodes - 1)]
    assert len(edge_text(canvas)) == len(labels)
    canvas, _, mark = tree.draw(
        layout=layout,
        edge_type=edge_type,
        edge_labels=np.arange(tree.nnodes - 1),
        edge_mask=(0, 0, 1),
    )
    assert not edge_text(canvas)


def test_edge_label_bounds_and_automatic_size():
    """Measure shifted text at its midpoint, and reserve room on the canvas."""
    tree = support_tree()
    _, _, plain = tree.draw(tip_labels=False)
    canvas, _, mark = tree.draw(
        tip_labels=False,
        edge_labels=[""] * 4 + ["A long branch label", ""],
        edge_labels_style={"font-size": 28, "anchor-shift": 55, "baseline-shift": 20},
    )
    coords, extents = mark.extents(["x", "y"])
    selected, labels = mark.get_edge_label_data()
    np.testing.assert_allclose([coords[0][-1], coords[1][-1]], selected[0])
    measured = toyplot.text.extents(labels, angle=0, style=mark.get_edge_label_style())
    np.testing.assert_allclose([i[-1] for i in extents], np.asarray(measured).ravel())
    from toytree.drawing.src.axes.setup_canvas import get_linear_width_and_height

    assert get_linear_width_and_height(mark)[0] > get_linear_width_and_height(plain)[0]
    assert len(edge_text(canvas)) == 1
    # Returned extent arrays must not mutate the cache.
    coords[0][-1] = 999
    assert mark.extents(["x", "y"])[0][0][-1] != 999


@pytest.mark.parametrize("shared", [False, True])
@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
def test_multitree_grid_forwards_and_fits_edge_labels(shared, layout):
    """Grid labels and shifted text survive both automatic and shared fitting."""
    tree = support_tree()
    canvas, axes, marks = toytree.mtree([tree, tree.copy()]).draw(
        shape=(1, 2),
        shared_axes=shared,
        layout=layout,
        tip_labels=False,
        edge_labels="support",
        edge_labels_style={"font-size": 22, "anchor-shift": 45},
    )
    assert len(edge_text(canvas)) == 2
    assert all(mark.edge_mask.sum() == 1 for mark in marks)
    for axis, mark in zip(axes, marks):
        coords, labels = mark.get_edge_label_data()
        x = axis.project("x", coords[:, 0])
        y = axis.project("y", coords[:, 1])
        ext = toyplot.text.extents(labels, angle=0, style=mark.get_edge_label_style())
        # The iterative fitter allows subpixel overflow by design.
        tolerance = TOYTREE_CARTESIAN_FIT_PX_TOL
        assert (x + ext[0]).min() >= axis._xmin_range - tolerance
        assert (x + ext[1]).max() <= axis._xmax_range + tolerance
        assert (y + ext[2]).min() >= axis._ymin_range - tolerance
        assert (y + ext[3]).max() <= axis._ymax_range + tolerance


@pytest.mark.parametrize("visible", [False, True])
@pytest.mark.parametrize("full", [False, True])
def test_explicit_stem_array_selection(visible, full):
    """Only a full label vector and an explicitly selected visible stem label it."""
    tree = support_tree()
    tree.treenode._dist = 2
    mask = np.zeros(tree.nnodes, dtype=bool)
    mask[-1] = True
    n = tree.nnodes if full else tree.nnodes - 1
    labels = np.arange(n)
    canvas, _, mark = tree.draw(root_stem=visible, edge_labels=labels, edge_mask=mask)
    assert len(edge_text(canvas)) == int(visible and full)
    assert labels.tolist() == list(range(n))
    assert mask[-1]
    assert mark.edge_mask[-1] == (visible and full)


@pytest.mark.parametrize("newick", ["a;", "(a:1);", "(a:1,b:1);"])
def test_small_trees_have_no_spurious_edge_labels(newick):
    """Degenerate trees do not acquire a root label at the origin."""
    tree = toytree.tree(newick)
    canvas, _, _ = tree.draw(edge_labels=True)
    assert not edge_text(canvas)
    canvas, _, _ = tree.draw(edge_labels=True, edge_mask=False)
    assert len(edge_text(canvas)) == tree.nnodes - 1


def test_edge_mask_does_not_hide_branch_paths():
    """Even a mask hiding every label leaves the entire tree visible."""
    tree = support_tree()
    canvas, _, _ = tree.draw(edge_labels=True, edge_mask=True)
    root = toyplot.html.render(canvas)
    edges = root.find(".//g[@class='toytree-Edges']")
    assert len(edges.findall("path")) == tree.nnodes - 1


def test_cloud_labels_and_dark_preset():
    """Cloud overrides and the dark preset use independent edge styling."""
    tree = support_tree()
    canvas, _, marks = toytree.mtree([tree, tree.copy()]).draw_cloud_tree(
        edge_labels="support",
        per_tree=[None, {"edge_mask": False}],
    )
    assert [int(m.edge_mask.sum()) for m in marks] == [1, 2]
    assert len(edge_text(canvas)) == 3
    _, _, mark = tree.draw(ts="d", edge_labels=True)
    assert mark.edge_labels_style["fill"] == mark.node_labels_style["fill"]
    assert TreeStyle().edge_labels_style is not TreeStyle().node_labels_style


def test_removed_argument_warns_and_keeps_nodes_at_nodes(capsys):
    """Legacy relocation is removed and follows unsupported-keyword handling."""
    tree = support_tree()
    assert "node_as_edge_data" not in inspect.signature(tree.draw).parameters
    canvas, _, mark = tree.draw(node_as_edge_data=True, node_labels=True)
    assert "node_as_edge_data" in capsys.readouterr().err
    assert not edge_text(canvas)
    assert not hasattr(mark, "node_as_edge_data")
