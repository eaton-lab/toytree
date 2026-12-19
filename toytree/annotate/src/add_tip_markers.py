#!/usr/bin/env python

"""Add tip symbols with optional alignment and feature-based color keys."""

from typing import Any, Mapping, Sequence, Tuple, TypeVar, Union

import numpy as np
from toyplot.mark import Mark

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
from toytree.drawing import Cartesian
from toytree.drawing.src.axes.lifecycle import invalidate_cartesian_fit_cache
from toytree.drawing.src.marks.mark_annotation import AnnotationMarker
from toytree.drawing.src.validation.validate_data import (
    validate_colors,
    validate_markers,
)
from toytree.drawing.src.validation.validate_nodes import (
    validate_node_style,
)
from toytree.drawing.src.validation.validate_utils import substyle_dict_to_css_dict
from toytree.utils import ToytreeError

Color = TypeVar("Color", str, tuple, np.ndarray)

__all__ = [
    "add_tip_markers",
]


@add_subpackage_method(AnnotationAPI)
def add_tip_markers(
    tree: ToyTree,
    axes: Cartesian,
    align: bool = None,
    marker: Union[str, Sequence[str]] = "o",
    size: Union[int, Sequence[int]] = 8,
    color: Union[Color, Sequence[Color]] = None,
    opacity: Union[float, Sequence[float]] = 1.0,
    mask: Union[np.ndarray, Tuple[int, int, int], bool, None] = None,
    style: Mapping[str, Any] = None,
    xshift: int = 0,
    yshift: int = 0,
) -> Mark | None:
    """Return toyplot Mark of markers aligned with tips of tree plot.

    Symbols use actual tip coordinates unless alignment is requested.
    Feature-based colors retain their mapping for automatic legends and
    color scales. Returns None when no tips are selected, after validating
    all inputs. Per-tip arrays use tip-index order and have length ntips.

    Parameters
    ----------
    axes: Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    align: bool
        If True markers align at the farthest tip position; if False
        markers align at each tip's position; if None markers align
        according to the tip_labels_align arg used during tree drawing.
        Circular alignment makes a constant-radius ring. Unrooted layouts
        support only align=False.
    marker: str or toyplot.marker.Marker or Sequence
        Marker shape, e.g., "o", "s", "^", "r2x1". See toyplot Markers.
    size: int or Sequence[int]
        Size of markers as single int or Sequence of ints, in px units.
    color: str, tuple, or array, or Sequence
        A single color, ntips colors, or a feature mapping such as
        ("state", "Set2"). The saved mapping includes all tips before masking.
        Numeric categories require a categorical map for a category legend.
    opacity: float or Sequence[float]
        Opacity of markers (fill & stroke) as a float or Sequence
        of floats. Note: fill and stroke opacities can be set
        separately using the style dict, but only as single values.
    mask: bool, tuple[int, int, int], np.ndarray, or None
        Controls shown tips. Accepted values are:
        - None: show all tips
        - bool: True shows all tips, False shows none
        - tuple: (show_tips, show_internal, show_root) shortcut
        - np.ndarray: boolean array of size ntips
    style: dict
        Marker style dict. See `toytree.core.NodeStyle` for options.
    xshift: int
        Marker shift in px. On linear layouts positive values move right.
        On circular layouts this shifts along arc span (tangential direction).
    yshift: int
        Marker shift in px. On linear layouts positive values move down.
        On circular layouts positive values move radially outward.

    Example
    -------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()
    >>> # add markers to all tips
    >>> m1 = tree.annotate.add_tip_markers(
    >>>     axes,
    >>>     marker='s',
    >>>     size=9,
    >>>     color='red',
    >>>     style={'stroke': 'white', 'stroke-width': 2.5}
    >>> )
    >>>
    >>> # add markers to selected tips
    >>> m2 = tree.annotate.add_tip_markers(
    >>>     axes, marker=">", size=20, mask=tree.get_tip_mask("r0", "r1")
    >>> )
    """
    # get mark for coordinates on plotted tree.
    mark = get_last_toytree_mark_for_tree(axes, tree)
    assert_tree_matches_mark(tree, mark)
    xshift = _finite_number(xshift, "xshift")
    yshift = _finite_number(yshift, "yshift")
    if style is not None and not isinstance(style, Mapping):
        raise TypeError("style must be a mapping.")
    if align is not None and not isinstance(align, (bool, np.bool_)):
        raise ToytreeError("align must be True, False, or None.")

    # get coordinates of the tip Nodes
    coords = mark.ntable[: tree.ntips].copy()
    layout = str(mark.layout)

    # align tips: if mark.tip_labels_align == True this is already done
    align = align if align is not None else mark.tip_labels_align
    if align:
        if layout == "r":
            coords[:, 0] = coords[:, 0].max()
        elif layout == "l":
            coords[:, 0] = coords[:, 0].min()
        elif layout == "u":
            coords[:, 1] = coords[:, 1].max()
        elif layout == "d":
            coords[:, 1] = coords[:, 1].min()
        elif layout.startswith("c"):
            # In circular layouts, align means equalize radial distance from
            # the root so markers form a constant-radius ring.
            root_xy = np.asarray(
                getattr(mark, "layout_center", mark.ntable[tree.treenode.idx]),
                dtype=float,
            )
            dxy = coords - root_xy
            radii = np.sqrt(np.sum(dxy * dxy, axis=1))
            max_radius = float(np.max(radii))
            unit = np.divide(
                dxy,
                radii[:, None],
                out=np.zeros_like(dxy),
                where=radii[:, None] > 0,
            )
            coords = root_xy + unit * max_radius
        else:
            raise ToytreeError(
                "Aligned tip markers require a linear or circular layout; "
                "use align=False for unrooted trees."
            )

    # Normalize mask to a tip-level boolean array.
    if mask is None:
        mask_arr = tree.get_tip_mask(show_tips=True)
    elif isinstance(mask, (bool, np.bool_)):
        mask_arr = tree.get_tip_mask(show_tips=bool(mask))
    elif isinstance(mask, tuple):
        if len(mask) != 3 or any(v not in (0, 1) for v in mask):
            raise ValueError("mask tuple must contain three Boolean show flags.")
        mask_arr = tree.get_node_mask(
            show_tips=bool(mask[0]),
            show_internal=bool(mask[1]),
            show_root=bool(mask[2]),
        )[: tree.ntips]
    else:
        arr = np.asarray(mask)
        if arr.ndim != 1 or arr.size != tree.ntips or arr.dtype != np.bool_:
            raise ValueError(
                "mask must be a one-dimensional Boolean array of length ntips."
            )
        mask_arr = arr.copy()

    # update node_style setting
    style = {} if style is None else style
    style = validate_node_style(tree, style=None, **style)
    style = substyle_dict_to_css_dict(style.__dict__)

    # update node colors setting; sets to None if only one color.
    color_mapping = {}
    colors, fill_color = validate_colors(
        tree,
        key="colors",
        size=tree.ntips,
        style={"colors": color},
        color_mapping=color_mapping,
    )

    # if fill_color then set to node_style.fill since node_colors = None
    if colors is None:
        if fill_color:
            style["fill"] = ToyColor(fill_color)  # overrides node_style.fill
        else:
            pass  # node_style.fill overrides
    else:
        colors = colors[mask_arr]
        style.pop("fill")

    # validate others and trim to mask
    markers = validate_markers(
        tree,
        key="node_markers",
        size=tree.ntips,
        style={"node_markers": marker},
    )[mask_arr]
    sizes = _annotation_numeric(tree, "size", size, tree.ntips)[mask_arr]
    opacity = _annotation_numeric(tree, "opacity", opacity, tree.ntips)[mask_arr]
    _check_style(style)
    if not mask_arr.any():
        return None

    # On circular layouts, interpret xshift/yshift in local arc axes:
    # xshift follows tangential span and yshift follows radial depth.
    if layout.startswith("c"):
        xshift_mark = 0.0
        yshift_mark = 0.0
        local_span = np.repeat(float(xshift), mask_arr.sum())
        local_depth = np.repeat(float(yshift), mask_arr.sum())
        root_xy = np.asarray(
            getattr(mark, "layout_center", mark.ntable[tree.treenode.idx]), dtype=float
        )
    else:
        xshift_mark = float(xshift)
        yshift_mark = float(yshift)
        local_span = None
        local_depth = None
        root_xy = None

    # create custom Mark that allows for [xy]shift
    mark = AnnotationMarker(
        ntable=coords[mask_arr],
        xshift=xshift_mark,
        yshift=yshift_mark,
        local_span=local_span,
        local_depth=local_depth,
        root_xy=root_xy,
        sizes=sizes,
        colors=colors,
        opacity=opacity,
        shapes=markers,
        style=style,
    )
    mark._toytree_source_tree = tree
    mark._color_mapping = color_mapping
    mark._legend_shape = "o"
    axes.add_mark(mark)
    invalidate_cartesian_fit_cache(axes)
    return mark
