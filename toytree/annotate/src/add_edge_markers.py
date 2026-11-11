#!/usr/bin/env python

"""Add edge markers and labels to a rendered tree."""

from typing import Any, Callable, Mapping, Sequence, Tuple, TypeVar, Union

import numpy as np

from toytree.annotate.src._shared.checks import (
    assert_tree_matches_mark,
    get_last_toytree_mark_for_tree,
)
from toytree.annotate.src._shared.style import _check_style, _finite_number
from toytree.color import ToyColor
from toytree.core import ToyTree
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.drawing import Cartesian, Mark
from toytree.drawing.src.geometry.root_stem import (
    annotation_count,
    color_vector,
    edge_midpoints,
)
from toytree.drawing.src.marks.mark_annotation import AnnotationMarker
from toytree.drawing.src.validation.validate_data import (
    validate_colors,
    validate_markers,
    validate_numeric,
)
from toytree.drawing.src.validation.validate_edge_labels import (
    coerce_edge_mask as _coerce_edge_mask,
)
from toytree.drawing.src.validation.validate_edge_labels import (
    validate_edge_labels,
)
from toytree.drawing.src.validation.validate_node_labels import (
    validate_node_labels_style,
)
from toytree.drawing.src.validation.validate_nodes import validate_node_style
from toytree.drawing.src.validation.validate_utils import substyle_dict_to_css_dict
from toytree.utils import ToytreeError

Color = TypeVar("Color", str, tuple, np.ndarray)

__all__ = [
    "add_edge_markers",
    "add_edge_labels",
    # "add_edge_pie_markers",  # see add_pie_markers.py
]


def _coerce_edge_values(
    tree: ToyTree,
    key: str,
    value: Any,
    validator: Callable[..., np.ndarray],
    nedges: int,
) -> np.ndarray | None:
    """Validate input on nodes first, then fallback to explicit edge arrays."""
    if (
        validator is validate_numeric
        and value is not None
        and not (
            isinstance(value, str)
            or (isinstance(value, tuple) and value and isinstance(value[0], str))
        )
    ):
        raw = np.asarray(value)
        if raw.ndim > 1 or raw.dtype.kind not in "iuf" or raw.size == 0:
            raise ToytreeError(
                f"{key} requires numeric scalars or a one-dimensional array."
            )
        if raw.ndim == 0:
            value = float(raw)
    style = {key: value}
    try:
        arr = validator(tree, key=key, size=tree.nnodes, style=style)
        from_nodes = True
    except ToytreeError:
        arr = validator(tree, key=key, size=nedges, style=style)
        from_nodes = False

    if arr is None:
        return None
    arr = np.array(arr, copy=True)
    if arr.ndim != 1:
        raise ToytreeError(f"{key} must resolve to a one-dimensional array.")
    if validator is validate_numeric:
        if not np.isfinite(arr).all():
            raise ToytreeError(f"{key} values must be finite.")
        if key in ("size", "opacity") and np.any(arr < 0):
            raise ToytreeError(f"{key} values must be nonnegative.")
        if key == "opacity" and np.any(arr > 1):
            raise ToytreeError("opacity values must lie between zero and one.")
    if not from_nodes:
        return arr
    return arr[:nedges].copy()


def _coerce_edge_colors(
    tree: ToyTree,
    color: Union[Color, Sequence[Color], None],
    nedges: int,
    color_mapping: dict,
) -> tuple[np.ndarray | None, ToyColor | None]:
    """Validate colors on nodes first, then fallback to explicit edge arrays."""
    style = {"color": color}
    try:
        colors, fill_color = validate_colors(
            tree,
            key="color",
            size=tree.nnodes,
            style=style,
            color_mapping=color_mapping,
        )
        from_nodes = True
    except ToytreeError:
        color_mapping.clear()
        colors, fill_color = validate_colors(
            tree,
            key="color",
            size=nedges,
            style=style,
            color_mapping=color_mapping,
        )
        from_nodes = False

    if colors is None:
        return None, fill_color
    colors = np.array(colors, copy=True)
    if not from_nodes:
        return colors, None
    return colors[:nedges].copy(), None


@add_subpackage_method(AnnotationAPI)
def add_edge_markers(
    tree: ToyTree,
    axes: Cartesian,
    marker: Union[str, Sequence[str]] = "o",
    size: Union[int, Sequence[int]] = 8,
    color: Union[Color, Sequence[Color]] = None,
    opacity: Union[float, Sequence[float]] = 1.0,
    mask: Union[np.ndarray, Tuple[int, int, int], None, bool] = None,
    xshift: float = 0.0,
    yshift: float = 0.0,
    style: Mapping[str, Any] = None,
) -> Mark | None:
    """Add marker annotations at plotted edge midpoints.

    This adds edge markers to the rendered tree associated with ``tree``
    on ``axes``. Plotted
    edges are indexed by the child-node indices ``0..nnodes-2``. A visible
    root stem occupies the final node slot and is annotated only when a
    tuple or full node mask explicitly enables the root. Short edge arrays
    do not supply stem values. Hidden stems ignore the root slot.

    Parameters
    ----------
    axes : Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    marker : str or toyplot.marker.Marker or Sequence
        Marker shape, e.g., "o", "s", "^", "r2x1". See toyplot Markers.
    size : int or Sequence[int]
        Finite nonnegative marker size in px, as a scalar or node/edge array.
    color : str, tuple, array, or Sequence
        A single color, node/edge color sequence, or feature mapping such as
        ("X", "Set2"). Feature mappings retain their full-node category colors
        or domain for automatic legends and color scales.
    opacity : float or Sequence[float]
        Opacity of markers (fill & stroke) as a single float or Sequence
        of floats. Note that fill and stroke opacity can be set
        separately using the style dict, but only as single values.
    mask : np.ndarray, tuple, bool, or None
        A boolean show-mask. Accepted forms are: bool, tuple
        (show_tips, show_internal, show_root), a node-sized boolean
        array (len=nnodes), or an edge-sized boolean array
        (len=nnodes-1). ``None`` uses the default node-mask behavior
        (show internal edges, hide tips and stem). Use ``False`` to show all
        parent-child edges. To select a visible stem, explicitly enable
        the root bit of a tuple or full node mask. Stem point annotations
        use its midpoint, with the same pixel shifts as other edges.
    xshift : float
        Shift marker horizontally by px units (+=right, -=left).
    yshift : float
        Shift marker vertically by px units (+=down, -=up).
    style : dict
        Marker style dict. See `toytree.core.NodeStyle` for options.

    Returns
    -------
    Mark
        A marker annotation mark, or None if the mask hides every edge.

    Raises
    ------
    ToytreeError
        If ``axes`` does not contain a matching tree mark, or if a mask
        or edge-level value array has an invalid size or dtype.

    Notes
    -----
    On rectangular phylograms, positions lie halfway along the branch-length
    segment; on circular phylograms they lie halfway along the radial segment.
    They are not midpoints of the entire elbow or arc-plus-branch path.
    Feature color mappings are saved before masking, so legends include masked
    categories and retain their colors after subsequent tree-data changes.
    Numeric opacities must be finite and between zero and one. Offsets are in
    pixels. Invalid numeric controls are rejected before a mark is attached.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()
    >>> m1 = tree.annotate.add_edge_markers(
    >>>     axes,
    >>>     marker='s',
    >>>     size=9,
    >>>     color='red',
    >>>     style={'stroke': 'white', 'stroke-width': 2.5}
    >>> )
    """
    # get mark for coordinates on plotted tree.
    mark = get_last_toytree_mark_for_tree(axes, tree)
    assert_tree_matches_mark(tree, mark)
    xshift = _finite_number(xshift, "xshift")
    yshift = _finite_number(yshift, "yshift")
    if style is not None and not isinstance(style, Mapping):
        raise TypeError("style must be a mapping.")

    # plotted edges correspond to non-root child indices (0..nnodes-2).
    nedges = annotation_count(
        tree, mark, mask, color_vector(color), marker, size, opacity
    )

    # get coordinates of all real edges
    coords = edge_midpoints(mark)[:nedges]

    # mask some edges
    edge_mask = _coerce_edge_mask(
        tree=tree,
        mask=mask,
        nedges=nedges,
    )

    # set styles on top of defaults. Must run before node_colors.
    style = {} if style is None else style
    style = validate_node_style(tree, style=style, **style)
    style = substyle_dict_to_css_dict(style.__dict__)

    # update node colors setting; sets to None if only one color.
    color_mapping = {}
    colors, fill_color = _coerce_edge_colors(
        tree=tree,
        color=color,
        nedges=nedges,
        color_mapping=color_mapping,
    )

    # if fill_color then set to node_style.fill since node_colors = None
    if colors is None:
        if fill_color:
            style["fill"] = ToyColor(fill_color)  # overrides node_style.fill
        else:
            pass  # node_style.fill overrides
    else:
        colors = colors[edge_mask]
        style.pop("fill", None)

    markers = _coerce_edge_values(
        tree=tree,
        key="edge_markers",
        value=marker,
        validator=validate_markers,
        nedges=nedges,
    )[edge_mask]
    sizes = _coerce_edge_values(
        tree=tree,
        key="size",
        value=size,
        validator=validate_numeric,
        nedges=nedges,
    )[edge_mask]
    opacity = _coerce_edge_values(
        tree=tree,
        key="opacity",
        value=opacity,
        validator=validate_numeric,
        nedges=nedges,
    )[edge_mask]

    _check_style(style)
    if not edge_mask.any():
        return None
    coords = coords[edge_mask, :]

    # plot edge markers as scatterplot markers
    mark = AnnotationMarker(
        ntable=coords,
        xshift=xshift,
        yshift=yshift,
        sizes=sizes,
        colors=colors,
        opacity=opacity,
        shapes=markers,
        local_span=None,
        local_depth=None,
        root_xy=None,
        style=style,
    )
    mark._toytree_source_tree = tree
    mark._color_mapping = color_mapping
    mark._legend_shape = "o"
    axes.add_mark(mark)
    return mark


@add_subpackage_method(AnnotationAPI)
def add_edge_labels(
    tree: ToyTree,
    axes: Cartesian,
    labels: bool | str | Sequence | tuple = "idx",
    color: Union[Color, Sequence[Color]] = None,
    opacity: Union[float, Sequence[float]] = 1.0,
    font_size: Union[int, None] = 12,
    angle: Union[int, Sequence[int]] = 0,
    mask: Union[np.ndarray, Tuple[int, int, int], None, bool] = None,
    xshift: int = 0,
    yshift: int = 0,
    style: Mapping[str, Any] = None,
) -> Mark | None:
    """Add text annotations at plotted edge midpoints.

    This adds edge labels to the rendered tree associated with ``tree``
    on ``axes``. Plotted
    edges are indexed by the child-node indices ``0..nnodes-2``. A visible
    root stem occupies the final node slot and is annotated only when a
    tuple or full node mask explicitly enables the root. Short edge arrays
    do not supply stem values. Hidden stems ignore the root slot.

    With mask=None, named support inputs (including formatted tuples) show
    equal finite support once at a bifurcating root, on the smaller child
    index. Explicit masks override this rule. Missing labels are blank and
    are skipped before formatting.

    Parameters
    ----------
    axes : Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    labels : bool, str, tuple, or Sequence
        A sequence of labels in node-idx or edge-idx traversal order.
        Length can be ``nnodes`` (node values) or ``nnodes-1``
        (explicit plotted-edge values). Use '' to skip a label on an
        edge. You can also enter a single feature name as a str.
    color : str, tuple, array, or Sequence
        A single color, node/edge color sequence, or feature mapping such as
        ("X", "Set2"). Feature mappings support automatic legends and scales;
        these describe the label colors, not the text values.
    opacity : float or Sequence[float]
        A single opacity or Sequence of opacities for edge labels.
    font_size : float
        Finite nonnegative font size in px. Overrides the style setting.
        None uses the style font size; zero is honored explicitly.
    angle : int or Sequence[int]
        A single angle applied to all labels, or Sequence of angles.
    mask : np.ndarray, tuple, bool, or None
        A boolean show-mask. Accepted forms are: bool, tuple
        (show_tips, show_internal, show_root), a node-sized boolean
        array (len=nnodes), or an edge-sized boolean array
        (len=nnodes-1). ``None`` uses the default node-mask behavior
        (show internal edges, hide tips and stem). Use ``False`` to show all
        parent-child edges. To select a visible stem, explicitly enable
        the root bit of a tuple or full node mask. Stem point annotations
        use its midpoint, with the same pixel shifts as other edges.
    xshift : int
        Shift label horizontally by px units (+=right, -=left).
    yshift : int
        Shift label vertically by px units (+=down, -=up).
    style : dict
        Style dict. See `toytree.core.NodeLabelStyle` for options.

    Returns
    -------
    Mark
        A text annotation mark, or None if the mask hides every edge.

    Raises
    ------
    ToytreeError
        If ``axes`` does not contain a matching tree mark, or if a mask
        or edge-level value array has an invalid size or dtype.

    Notes
    -----
    On rectangular phylograms, positions lie halfway along the branch-length
    segment; on circular phylograms they lie halfway along the radial segment.
    They are not midpoints of the entire elbow or arc-plus-branch path.
    Feature color mappings are saved before masking, so legends include masked
    categories and retain their colors after subsequent tree-data changes.
    Numeric opacities must be finite and between zero and one. Offsets are in
    pixels. Invalid numeric controls are rejected before a mark is attached.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()
    >>> m1 = tree.annotate.add_edge_labels(
    >>>     axes,
    >>>     labels=tree.get_node_data("idx"),
    >>>     color='blue',
    >>>     style={'font-size': 16, 'baseline-shift': 8}
    >>> )
    """
    # get mark for coordinates on plotted tree.
    mark = get_last_toytree_mark_for_tree(axes, tree)
    assert_tree_matches_mark(tree, mark)
    xshift = _finite_number(xshift, "xshift")
    yshift = _finite_number(yshift, "yshift")
    if style is not None and not isinstance(style, Mapping):
        raise TypeError("style must be a mapping.")

    # plotted edges correspond to non-root child indices (0..nnodes-2).
    nedges = annotation_count(
        tree, mark, mask, labels, color_vector(color), opacity, angle
    )
    coords = edge_midpoints(mark)[:nedges]

    labels, edge_mask = validate_edge_labels(tree, labels, mask, nedges)
    if labels is None:
        return None
    labels = labels[edge_mask]

    # set styles on top of defaults
    style = {} if style is None else style
    style = validate_node_labels_style(tree, style=None, **style)
    style = substyle_dict_to_css_dict(style.__dict__)

    # None defers to the style; zero is an explicit size, not a default.
    if font_size is not None:
        if _finite_number(font_size, "font_size") < 0:
            raise ToytreeError("font_size must be nonnegative.")
        style["font-size"] = font_size

    # check colors
    color_mapping = {}
    label_colors, fill_color = _coerce_edge_colors(
        tree=tree,
        color=color,
        nedges=nedges,
        color_mapping=color_mapping,
    )
    if label_colors is None:
        if fill_color:
            style["fill"] = ToyColor(fill_color)  # overrides ..._style.fill
        else:
            pass  # node_style.fill overrides
    else:
        label_colors = label_colors[edge_mask]
        style.pop("fill", None)

    opacity = _coerce_edge_values(
        tree=tree,
        key="opacity",
        value=opacity,
        validator=validate_numeric,
        nedges=nedges,
    )[edge_mask]
    angle = _coerce_edge_values(
        tree=tree,
        key="angle",
        value=angle,
        validator=validate_numeric,
        nedges=nedges,
    )[edge_mask]

    # expand xshift,yshift args as anchor_shift,baseline_shift
    style["-toyplot-anchor-shift"] += xshift
    style["baseline-shift"] -= yshift

    # add text at Node positions + half length of dists.
    _check_style(style)
    if not edge_mask.any():
        return None
    coords = coords[edge_mask, :]
    mark = axes.text(
        coords[:, 0],
        coords[:, 1],
        labels,
        color=label_colors,
        opacity=opacity,
        angle=angle,
        style=style,
        annotation=True,
    )
    mark._toytree_source_tree = tree
    mark._color_mapping = color_mapping
    mark._legend_shape = "s"
    return mark
