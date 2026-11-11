#!/usr/bin/env python

"""Add tip-aligned bar annotations to an existing tree drawing."""

from __future__ import annotations

from typing import Any, Mapping, Sequence, Tuple, TypeVar, Union

import numpy as np
from toyplot.mark import Mark

from toytree.annotate.src._shared.checks import (
    assert_tree_matches_mark,
    get_last_toytree_mark_for_tree,
    normalize_tip_mask,
)
from toytree.annotate.src._shared.style import _resolve_tip_opacity
from toytree.annotate.src._shared.tips import (
    _insert_mark_below_tree,
    _resolve_tip_overlay_auto_offset,
)
from toytree.color import ToyColor
from toytree.core import ToyTree
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.drawing import Cartesian
from toytree.drawing.src.axes.lifecycle import (
    finalize_cartesian_with_tip_bar_domains,
    invalidate_cartesian_fit_cache,
)
from toytree.drawing.src.axes.scale_bar import (
    _install_host_fit_invalidation_add_mark_hook,
)
from toytree.drawing.src.marks.mark_tip_tracks import AnnotationTipBarMark
from toytree.drawing.src.validation.validate_data import validate_colors
from toytree.drawing.src.validation.validate_utils import substyle_dict_to_css_dict
from toytree.utils import ToytreeError

Color = TypeVar("Color", str, tuple, np.ndarray)

__all__ = ["add_tip_bars"]


def _coerce_tip_metric_data(
    tree: ToyTree,
    data: str | Sequence[float] | None,
) -> np.ndarray:
    """Return one finite non-negative tip-sized numeric array in tip order."""
    if data is None:
        arr = np.ones(tree.ntips, dtype=float)
    elif isinstance(data, str):
        arr = np.asarray(tree.get_tip_data(data), dtype=float)
    else:
        arr = np.asarray(data)
        if arr.ndim == 0:
            raise ToytreeError(
                "'data' must be a tip-sized numeric sequence or a tip feature name."
            )
        if arr.ndim != 1:
            raise ToytreeError("'data' must be a one-dimensional tip-sized sequence.")
        if arr.size != tree.ntips:
            raise ToytreeError(
                f"'data' must be size ntips ({tree.ntips}), not {arr.size}."
            )
        try:
            arr = arr.astype(float, copy=False)
        except (TypeError, ValueError) as exc:
            raise ToytreeError("'data' must contain numeric tip data.") from exc

    if arr.size != tree.ntips:
        raise ToytreeError(
            f"'data' must resolve to size ntips ({tree.ntips}), not {arr.size}."
        )
    if np.any(~np.isfinite(arr)):
        raise ToytreeError("'data' must contain only finite numeric data.")
    if np.any(arr < 0.0):
        raise ToytreeError("'data' must be non-negative.")
    return np.array(arr, dtype=float, copy=True)


def _build_tip_hover_labels(tree: ToyTree, values: np.ndarray) -> np.ndarray:
    """Return default hover text in tip order for one tip-bar mark."""
    return np.asarray(
        [f"{tree[idx].name}: {value:.12g}" for idx, value in enumerate(values)],
        dtype=str,
    )


@add_subpackage_method(AnnotationAPI)
def add_tip_bars(
    tree: ToyTree,
    axes: Cartesian,
    data: str | Sequence[float] | None = None,
    color: Union[Color, Sequence[Color], tuple, None] = None,
    depth: float = 100.0,
    offset: float | None = None,
    width: float = 0.8,
    opacity: Union[float, Sequence[float], None] = None,
    mask: Union[np.ndarray, Tuple[int, int, int], None, bool] = None,
    style: Mapping[str, Any] | None = None,
    below: bool = True,
    hover: bool = True,
) -> Mark:
    """Add tip-aligned quantitative bars to an existing tree drawing.

    Bars occupy the tip slots defined by neighboring tip midpoints, just
    like :func:`add_tip_tiles`, but each tip receives its own outward bar
    length based on the corresponding numeric value. Values are normalized
    to the largest tip value so that the maximum visible bar reaches
    ``depth`` pixels from the baseline.

    Parameters
    ----------
    tree : ToyTree
        Tree associated with the existing drawing on ``axes``.
    axes : Cartesian
        Cartesian axes containing a previously drawn tree mark.
    data : str, sequence of float, or None, default=None
        Tip feature name or tip-sized numeric sequence to render as bar
        lengths. Values must be finite and non-negative. When None, bars use
        unit data so every visible tip reaches the full requested ``depth``
        and companion mark scale bars use a ``0..1`` domain.
    color : Color, sequence, tuple, or None, default=None
        Bar fill color specification. Supports a single color, per-tip
        colors, or feature mapping tuples such as ``("feature", "cmap")``.
        If None, bars use ``style["fill"]`` when provided, otherwise they
        default to light grey.
    depth : float, default=100.0
        Maximum bar length in pixel units after normalization.
    offset : float or None, default=None
        Distance from the tip edge in pixel units to the bar baseline. When
        None, the gap is set to the furthest outward shown tip-label extent
        plus 10 pixels, or to the furthest shown tip-node extent plus 10
        pixels when the tree drawing has no tip labels.
    width : float, default=0.8
        Proportion of each tip slot occupied by the bar, from ``0`` to ``1``.
        Values below ``1`` leave centered gaps between neighboring bars.
    opacity : float, sequence, or None, default=None
        Bar fill opacity. When None, bars keep ``style["fill-opacity"]`` if
        provided and otherwise use the default visible fill opacity. A scalar
        sets one shared fill opacity for all bars. A tip-sized sequence
        applies per-bar fill opacity and overrides any shared style opacity.
        Explicit opacity values must be finite and between zero and one.
    mask : bool, tuple[int, int, int], np.ndarray, or None, default=None
        Controls shown tips. Accepted values are:
        - None: show all tips
        - bool: True shows all tips, False shows none
        - tuple: (show_tips, show_internal, show_root) shortcut
        - np.ndarray: one-dimensional boolean array of size ntips
    style : Mapping[str, Any] or None, default=None
        Optional CSS-style mapping for the bar paths. Use this to set
        properties such as ``stroke``, ``stroke-width``,
        ``stroke-dasharray``, ``fill``, or ``fill-opacity``. Explicit
        ``color`` and ``opacity`` arguments override fill-related entries.
    below : bool, default=True
        If True, place the bar mark below the associated tree mark in
        scenegraph render order.
    hover : bool, default=True
        If True, show ``"{name}: {value}"`` tooltips for visible bars using
        the anchored tip-node name and the raw data value.

    Returns
    -------
    Mark
        Added annotation mark.

    Raises
    ------
    ToytreeError
        If inputs are invalid or layout is unsupported.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, _ = tree.draw(layout="r")
    >>> tree.annotate.add_tip_bars(
    ...     axes,
    ...     data=[0, 1, 2, 3, 4, 5],
    ...     offset=None,
    ...     style={"stroke": "black", "stroke-width": 1.5},
    ... )
    >>> canvas, axes, _ = tree.draw();
    >>> tree.annotate.add_tip_bars(
    ...     axes,
    ...     data="dist",
    ...     offset=0.0,
    ...     opacity=0.5,
    ...     color="violet",
    ...     below=True,
    ... )
    """
    tmark = get_last_toytree_mark_for_tree(axes, tree)
    assert_tree_matches_mark(tree, tmark)

    depth = float(depth)
    width = float(width)
    if (not np.isfinite(depth)) or depth <= 0.0:
        raise ToytreeError("depth must be a finite float > 0")
    if (not np.isfinite(width)) or width <= 0.0 or width > 1.0:
        raise ToytreeError("width must be a finite float in the interval (0, 1].")

    layout = str(tmark.layout)
    if not (layout in ("r", "l", "u", "d") or layout.startswith("c")):
        raise ToytreeError(
            "add_tip_bars supports rectangular layouts (r/l/u/d) and circular "
            "layouts (c*)."
        )

    show = normalize_tip_mask(tree, mask)
    offset = (
        _resolve_tip_overlay_auto_offset(tree, tmark, show)
        if offset is None
        else float(offset)
    )
    if not np.isfinite(offset):
        raise ToytreeError("offset must be a finite float")

    raw_data = _coerce_tip_metric_data(tree, data)
    max_value = float(np.max(raw_data))
    if max_value == 0.0:
        bar_depths = np.zeros(tree.ntips, dtype=float)
    else:
        bar_depths = (raw_data / max_value) * depth

    style = {} if style is None else substyle_dict_to_css_dict(dict(style))
    style.setdefault("stroke", "none")
    color_mapping = {}
    colors, fill_color = validate_colors(
        tree,
        key="colors",
        size=tree.ntips,
        style={"colors": color},
        color_mapping=color_mapping,
    )
    if colors is None:
        if fill_color is not None:
            fill_color = ToyColor(fill_color)
        elif "fill" in style:
            fill_color = ToyColor(style["fill"])
        else:
            fill_color = ToyColor("lightgrey")

    style, opacity_all = _resolve_tip_opacity(tree, style, opacity, "fill")
    hover_labels = _build_tip_hover_labels(tree, raw_data) if hover else None

    amark = AnnotationTipBarMark(
        ntable=np.array(tmark.ttable[: tree.ntips], dtype=float, copy=True),
        root_xy=np.asarray(
            getattr(tmark, "layout_center", tmark.ntable[tree.treenode.idx]),
            dtype=float,
        ),
        host_tree_mark=tmark,
        layout=layout,
        offset=offset,
        width=width,
        show=show,
        values=np.asarray(raw_data, dtype=float),
        value_min=0.0,
        value_max=max_value,
        max_bar_depth=depth,
        bar_depths=np.asarray(bar_depths, dtype=float),
        colors=colors,
        fill_color=fill_color,
        opacity=opacity_all,
        hover_labels=hover_labels,
        style=style,
    )
    amark._toytree_source_tree = tree
    amark._color_mapping = color_mapping
    amark._legend_shape = "s"
    axes.add_mark(amark)
    if below:
        _insert_mark_below_tree(axes, tmark, amark)
    if not getattr(axes, "_toytree_companion_add_mark_hook_installed", False):
        invalidate_cartesian_fit_cache(axes)
        finalize_cartesian_with_tip_bar_domains(axes)
        _install_host_fit_invalidation_add_mark_hook(axes)
    return amark
