#!/usr/bin/env python

"""Add node markers, text labels, and height intervals to tree drawings."""

from numbers import Integral
from typing import Any, Mapping, Sequence, Tuple, TypeVar, Union

import numpy as np

from toytree.annotate.src._shared.checks import (
    assert_tree_matches_mark,
    get_last_toytree_mark_for_tree,
)
from toytree.annotate.src._shared.style import (
    _annotation_numeric,
    _check_style,
    _finite_number,
)
from toytree.color import ToyColor
from toytree.core import ToyTree
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.drawing import Cartesian, Mark
from toytree.drawing.src.axes.lifecycle import invalidate_cartesian_fit_cache
from toytree.drawing.src.marks.mark_annotation import AnnotationMarker, AnnotationRect
from toytree.drawing.src.validation.validate_data import (
    validate_colors,
    validate_labels,
    validate_markers,
    validate_mask,
)
from toytree.drawing.src.validation.validate_node_labels import (
    validate_node_labels_style,
)
from toytree.drawing.src.validation.validate_nodes import validate_node_style
from toytree.drawing.src.validation.validate_utils import substyle_dict_to_css_dict
from toytree.utils import ToytreeError

Color = TypeVar("Color", str, tuple, np.ndarray)
__all__ = [
    "add_node_markers",
    "add_node_labels",
    "add_node_bars",
    # "add_node_histograms",
    # "add_node_densigrams",
    # "add_node_pie_markers",  # see add_pie_markers.py
]


def _node_mask(tree, mask):
    """Validate a full-node Boolean show mask before indexing data."""
    if isinstance(mask, np.bool_):
        mask = bool(mask)
    if isinstance(mask, tuple):
        if len(mask) != 3 or any(v not in (0, 1) for v in mask):
            raise ToytreeError("mask tuple must contain three Boolean show flags.")
    elif mask is not None and not isinstance(mask, bool):
        arr = np.asarray(mask)
        if arr.ndim != 1 or arr.size != tree.nnodes or arr.dtype != np.bool_:
            raise ToytreeError(
                "mask must be a one-dimensional Boolean array of length nnodes."
            )
    return validate_mask(tree, style={"node_mask": mask}).copy()


def _node_numeric(tree, key, value):
    """Validate numeric controls on all nodes before masking."""
    return _annotation_numeric(tree, key, value, tree.nnodes)


def _node_drawing(tree, axes, xshift, yshift, style):
    """Resolve the source tree and validate controls before adding marks."""
    mark = get_last_toytree_mark_for_tree(axes, tree)
    assert_tree_matches_mark(tree, mark)
    _finite_number(xshift, "xshift")
    _finite_number(yshift, "yshift")
    if style is not None and not isinstance(style, Mapping):
        raise TypeError("style must be a mapping.")
    return mark


@add_subpackage_method(AnnotationAPI)
def add_node_markers(
    tree: ToyTree,
    axes: Cartesian,
    marker: Union[str, Sequence[str]] = "o",
    size: Union[int, Sequence[int]] = 8,
    color: Union[Color, Sequence[Color]] = None,
    opacity: Union[float, Sequence[float]] = 1.0,
    mask: Union[np.ndarray, Tuple[int, int, int], bool, None] = None,
    xshift: int = 0,
    yshift: int = 0,
    style: Mapping[str, Any] = None,
) -> Mark | None:
    """Return a toyplot Mark of node markers added to a tree plot.

    This adds node markers to the rendered tree associated with ``tree``
    on the Cartesian axes using the coordinates of plotted Nodes. The
    shape, size, color, and style of markers can be modified. Returns None
    when no nodes are selected, after validating all inputs.

    Parameters
    ----------
    axes: Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    marker: str or toyplot.marker.Marker or Sequence
        Marker shape, e.g., "o", "s", "^", "r2x1". See toyplot Markers.
    size: int or Sequence[int]
        Size of markers as single int or Sequence of ints, in px units.
    color: str, tuple, or array, or Sequence
        Color of markers as a single color, per-node colors, or a feature
        mapping such as "state" or ("state", "Set2"). Feature mappings retain
        their original full-node colors and domain for
        add_legend_from_annotation_marker and add_color_scale_from_annotation_marker.
        Numeric states need a categorical map such as Set2 for a category legend.
    opacity: float or Sequence[float]
        Opacity of markers (fill & stroke) as a float or Sequence
        of floats. Note: fill and stroke opacities can be set
        separately using the style dict, but only as single values.
    mask: np.array or None
        None shows internal nodes and the root. False shows all nodes;
        True hides all nodes. A Boolean array of length nnodes uses True
        to show a node. A tuple selects (show_tips, show_internal, show_root).
    style: dict
        Marker style dict. See `toytree.core.NodeStyle` for options.
    xshift: int
        Shift marker horizontally by px units (+=right, -=left).
    yshift: int
        Shift marker vertically by px units (+=down, -=up).

    Examples
    --------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()
    >>> # add markers to all Nodes
    >>> m1 = tree.annotate.add_node_markers(
    >>>     axes,
    >>>     marker='s',
    >>>     size=9,
    >>>     color='red',
    >>>     style={'stroke': 'white', 'stroke-width': 2.5}
    >>> )
    >>>
    >>> # add markers to only a few Nodes
    >>> m2 = tree.annotate.add_node_markers(
    >>>     axes, marker=">", size=20, mask=tree.get_node_mask(9)
    >>> )
    """
    # get mark for coordinates on plotted tree.
    mark = _node_drawing(tree, axes, xshift, yshift, style)
    coords = mark.ntable

    # get mask and apply to all other styles below
    mask = _node_mask(tree, mask)

    # update node_style setting
    style = {} if style is None else style
    style = validate_node_style(tree, style=None, **style)
    style = substyle_dict_to_css_dict(style.__dict__)

    # update node colors setting; sets to None if only one color.
    # Keep the original full-node mapping before applying the display mask.
    # Legends and color scales must describe these rendered colors even if
    # the tree's feature values change after the annotation is created.
    color_mapping = {}
    colors, fill_color = validate_colors(
        tree,
        key="color",
        size=tree.nnodes,
        style={"color": color},
        color_mapping=color_mapping,
    )

    # if fill_color then set to node_style.fill since colors = None
    if colors is None:
        if fill_color:
            style["fill"] = ToyColor(fill_color)  # overrides node_style.fill
        else:
            pass  # node_style.fill overrides
    else:
        colors = colors[mask]
        style.pop("fill", None)

    # validate others and trim to mask
    markers = validate_markers(
        tree, key="marker", size=tree.nnodes, style={"marker": marker}
    )[mask]
    sizes = _node_numeric(tree, "size", size)[mask]
    opacity = _node_numeric(tree, "opacity", opacity)[mask]

    _check_style(style)
    if not mask.any():
        return None
    mark = AnnotationMarker(
        ntable=coords[mask],
        xshift=xshift,
        yshift=yshift,
        sizes=sizes,
        colors=colors,
        opacity=opacity,
        shapes=markers,
        style=style,
        local_span=None,
        local_depth=None,
        root_xy=None,
    )
    mark._toytree_source_tree = tree
    mark._color_mapping = color_mapping
    mark._legend_shape = "o"
    axes.add_mark(mark)
    invalidate_cartesian_fit_cache(axes)
    return mark


@add_subpackage_method(AnnotationAPI)
def add_node_labels(
    tree: ToyTree,
    axes: Cartesian,
    labels: Union[str, Sequence[str]] = "idx",
    color: Union[Color, Sequence[Color]] = None,
    opacity: Union[float, Sequence[float]] = 1.0,
    font_size: Union[int, None] = 12,
    angle: Union[int, Sequence[int]] = 0,
    mask: Union[np.ndarray, Tuple[int, int, int], None] = None,
    xshift: int = 0,
    yshift: int = 0,
    style: Mapping[str, Any] = None,
) -> Mark | None:
    """Return a toyplot Mark of node labels added to a tree drawing.

    This adds node labels to the rendered tree associated with ``tree``
    on the Cartesian axes. Returns None when no nodes are selected.

    Parameters
    ----------
    axes: Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    labels: str or Sequence[str]
        A sequence of labels as strings in Node idx traversal order.
        The length must equal nnodes. Use '' to omit individual labels.
        You can also enter a single str
        as the name of a feature on the tree to extract data as labels,
        e.g., "idx" will show int idx labels for nodes. None or False
        disables labels and returns None.
    color: str, tuple, array or Sequence
        A single color, nnodes colors, or a feature mapping such as
        ("state", "Set2"). Feature mappings retain their full-node colors
        for automatic legends and continuous color scales.
    opacity: float or Sequence[float]
        A single opacity or Sequence of opacities for node labels.
    font_size: float
        Nonnegative font size in px, overriding style. None uses the style value.
    angle: int or Sequence[int]
        A single angle applied to all labels, or Sequence of angles.
    mask: np.array or None
        None shows internal nodes and the root. False shows all nodes;
        True hides all nodes. A Boolean array of length nnodes uses True
        to show a node. A tuple selects (show_tips, show_internal, show_root).
    xshift: int
        Shift label horizontally by px units (+=right, -=left).
    yshift: int
        Shift label vertically by px units (+=down, -=up).
    style: dict
        Style dict. See `toytree.core.NodeLabelStyle` for options.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()
    >>> m1 = tree.annotate.add_node_labels(
    >>>     axes,
    >>>     labels=tree.get_node_data("idx"),
    >>>     color='blue',
    >>>     style={'font-size': 16, 'baseline-shift': 8}
    >>> )
    """
    # get mark for coordinates on plotted tree.
    mark = _node_drawing(tree, axes, xshift, yshift, style)

    # Select the plotted nodes
    mask = _node_mask(tree, mask)
    coords = mark.ntable[mask]

    # check length and type of labels
    labels = validate_labels(
        tree, key="labels", size=tree.nnodes, style={"labels": labels}
    )
    if labels is not None:
        if labels.ndim != 1:
            raise ToytreeError("labels must be a one-dimensional array.")
        labels = labels[mask]

    # set styles on top of defaults
    style = {} if style is None else style
    style = validate_node_labels_style(tree, style=None, **style)
    style = substyle_dict_to_css_dict(style.__dict__)

    # override font size
    if font_size is not None:
        if _finite_number(font_size, "font_size") < 0:
            raise ToytreeError("font_size must be nonnegative.")
        style["font-size"] = font_size

    # update node colors setting; sets to None if only one color.
    color_mapping = {}
    node_colors, fill_color = validate_colors(
        tree,
        key="color",
        size=tree.nnodes,
        style={"color": color},
        color_mapping=color_mapping,
    )

    # if fill_color then set to node_style.fill since node_colors = None
    if node_colors is None:
        if fill_color:
            style["fill"] = ToyColor(fill_color)  # overrides node_style.fill
        else:
            pass  # node_style.fill overrides
    else:
        node_colors = node_colors[mask]
        style.pop("fill", None)

    # ...
    opacity = _node_numeric(tree, "opacity", opacity)[mask]
    angle = _node_numeric(tree, "angle", angle)[mask]

    # expand xshift,yshift args as anchor_shift,baseline_shift
    style["-toyplot-anchor-shift"] += xshift
    style["baseline-shift"] -= yshift

    _check_style(style)
    if labels is None or not mask.any():
        return None

    # Add text at the plotted node positions.
    mark = axes.text(
        coords[:, 0],
        coords[:, 1],
        labels,
        color=node_colors,
        opacity=opacity,
        angle=angle,
        style=style,
        annotation=True,
    )
    mark._toytree_source_tree = tree
    mark._color_mapping = color_mapping
    mark._legend_shape = "s"
    invalidate_cartesian_fit_cache(axes)
    return mark


@add_subpackage_method(AnnotationAPI)
def add_node_bars(
    tree: ToyTree,
    axes: Cartesian,
    bar_min: Union[int, Sequence[int], str],
    bar_max: Union[int, Sequence[int], str],
    color: Union[Color, Sequence[Color]] = None,
    mask: Union[np.ndarray, bool, Tuple, None] = (0, 1, 1),
    size: Union[float, Sequence[float]] = 0.5,
    opacity: Union[float, Sequence[float]] = 0.7,
    xshift: int = 0,
    yshift: int = 0,
    style: Mapping[str, Any] = None,
    z_index: int = 0,
) -> Mark | None:
    """Return a toyplot marker to add bars at Nodes.

    This is commonly used to display uncertainty intervals on node ages.
    Bars use node heights on linear layouts (r, l, u, d) with branch lengths
    enabled. Limits are absolute heights, not offsets from each node.
    Thickness is in tree-spacing units; pixel shifts move right and down.
    Returns None when no nodes are selected, after validating all inputs.

    Parameters
    ----------
    axes: Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    bar_min: float, Series of float, or str
        Lower endpoint in node-height units, as a scalar, feature, or nnodes values.
    bar_max: float, Series of float, or str
        Upper endpoint in node-height units; must be >= bar_min at every node.
    color: str, tuple, array or Sequence
        A single color, nnodes colors, or a feature mapping such as
        ("state", "Set2"). Feature mappings retain their full-node colors
        for automatic legends and continuous color scales.
    mask: np.array or None
        None shows internal nodes and the root. False shows all nodes;
        True hides all nodes. A Boolean array of length nnodes uses True
        to show a node. A tuple selects (show_tips, show_internal, show_root).
    size: float or Sequence[float]
        Nonnegative thickness in tree-spacing units (default 0.5).
    opacity: float or Sequence[float]
        Opacity between zero and one, for all nodes or one value per node.
    xshift: int
        Shift bar horizontally by px units (+=right, -=left).
    yshift: int
        Shift bar vertically by px units (+=down, -=up).
    style: dict
        Style dict. See `toytree.core.NodeStyle` for options.
    z_index: int
        Index of annotation (default=0). Lower index makes the bars
        appears behind other marks (e.g., tree or other annotations).

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10, treeheight=1e5)
    >>> c, a, m = tree.draw()
    >>> node_height = tree.get_node_data("height").values
    >>> tree.annotate.add_node_bars(
    >>>     axes=a,
    >>>     bar_min=node_height * 0.5,
    >>>     bar_max=node_height * 1.5,
    >>>     size=0.33, z_index=-1, color='purple', opacity=0.4,
    >>> )
    """
    # get mark for coordinates of Nodes on plotted tree.
    mark = _node_drawing(tree, axes, xshift, yshift, style)

    # Select the plotted nodes
    mask = _node_mask(tree, mask)

    # get Node coordinates
    coords = mark.ntable.copy()[mask]

    # update node_style setting
    base_style = {"stroke": None, "fill-opacity": 0.5}
    if style is not None:
        base_style.update(style)
    style = validate_node_style(tree, style=None, **base_style)
    style = substyle_dict_to_css_dict(style.__dict__)

    # update node colors setting; sets to None if only one color.
    opacity = _node_numeric(tree, "opacity", opacity)[mask]
    color_mapping = {}
    colors, fill_color = validate_colors(
        tree,
        key="color",
        size=tree.nnodes,
        style={"color": color},
        color_mapping=color_mapping,
    )

    # if fill_color then set to node_style.fill since node_colors = None
    if colors is None:
        if fill_color:
            style["fill"] = ToyColor(fill_color)  # overrides node_style.fill
        else:
            pass  # node_style.fill overrides
    else:
        colors = colors[mask]
        style.pop("fill", None)

    # check values for positions
    bar_min = _node_numeric(tree, "bar_min", bar_min)
    bar_max = _node_numeric(tree, "bar_max", bar_max)
    if np.any(bar_min > bar_max):
        raise ToytreeError(
            "bar_min must be less than or equal to bar_max at every node."
        )
    bar_min, bar_max = bar_min[mask], bar_max[mask]
    sizes = _node_numeric(tree, "size", size)[mask]

    _check_style(style)
    if isinstance(z_index, (bool, np.bool_)) or not isinstance(z_index, Integral):
        raise ToytreeError("z_index must be an integer.")
    if mark.layout not in ("r", "l", "u", "d"):
        raise ToytreeError("Node bars require a linear layout: r, l, u, or d.")
    if not mark.use_edge_lengths:
        raise ToytreeError("Node-height bars require use_edge_lengths=True.")
    if not mask.any():
        return None

    # Orient height intervals and retain the tree's translated baseline.
    if mark.layout == "r":
        xtable = np.column_stack([-bar_max, -bar_min]) + mark.xbaseline
        ytable = np.column_stack(
            [coords[:, 1] - sizes / 2.0, coords[:, 1] + sizes / 2.0]
        )
    elif mark.layout == "l":
        xtable = np.column_stack([bar_min, bar_max]) + mark.xbaseline
        ytable = np.column_stack(
            [coords[:, 1] - sizes / 2.0, coords[:, 1] + sizes / 2.0]
        )
    elif mark.layout == "d":
        xtable = np.column_stack(
            [coords[:, 0] - sizes / 2.0, coords[:, 0] + sizes / 2.0]
        )
        ytable = np.column_stack([bar_min, bar_max]) + mark.ybaseline
    elif mark.layout == "u":
        xtable = np.column_stack(
            [coords[:, 0] - sizes / 2.0, coords[:, 0] + sizes / 2.0]
        )
        ytable = np.column_stack([-bar_max, -bar_min]) + mark.ybaseline

    # build the Mark
    mark = AnnotationRect(
        ntable=coords,
        xtable=xtable,
        ytable=ytable,
        colors=colors,
        opacity=opacity,
        xshift=xshift,
        yshift=yshift,
        style=style,
    )

    mark._toytree_source_tree = tree
    mark._color_mapping = color_mapping
    mark._legend_shape = "s"

    # z-index: option to set markers to appear UNDER the tree Mark
    axes._scenegraph._relationships["render"]._targets[axes].insert(z_index, mark)
    axes._scenegraph._relationships["map"]._targets[axes.x].insert(z_index, mark)
    axes._scenegraph._relationships["map"]._targets[axes.y].insert(z_index, mark)
    invalidate_cartesian_fit_cache(axes)
    return mark
