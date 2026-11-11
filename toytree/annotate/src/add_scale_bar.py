#!/usr/bin/env python

"""Modify ticks and labels on hidden companion axes into scale bars."""

from __future__ import annotations

from typing import Any, Callable, Literal, Sequence

from toyplot.mark import Mark

from toytree.annotate.src._shared.checks import (
    assert_tree_matches_mark,
    get_last_toytree_mark_for_tree,
)
from toytree.core import ToyTree
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.drawing import Cartesian, ToyTreeMark
from toytree.drawing.src.axes.scale_axes import (
    get_mark_scale_cartesian,
    get_toytree_scale_cartesian,
)
from toytree.drawing.src.axes.scale_bar import (
    _align_companion_scale_axes,
    _configure_companion_scale_axes,
    _install_companion_add_mark_hook,
    _prepare_axes_for_companion_update,
    _record_companion_sync_token,
    _sync_mark_scale_axes_finalized,
    _sync_tree_scale_axes_finalized,
    _validate_scale_align,
    _validate_scale_factor,
)
from toytree.drawing.src.marks.mark_tip_tracks import AnnotationTipPathMark
from toytree.utils import ToytreeError

__all__ = ["add_axes_scale_bar_to_tree", "add_axes_scale_bar_to_mark"]


def _add_axes_scale_bar_impl(
    tree: ToyTree,
    axes: Cartesian,
    axis: Literal["auto", "x", "y"] = "auto",
    show_spine: bool = True,
    show_ticks: bool = True,
    show_tick_labels: bool = True,
    label: str | None = None,
    label_center: Literal["axis", "spine"] = "spine",
    label_style: dict[str, Any] | None = None,
    label_offset: int | None = None,
    tick_locations: Sequence[float] | None = None,
    ticks_near: int = 0,
    ticks_far: int = 5,
    ticks_style: dict[str, Any] | None = None,
    tick_labels_style: dict[str, Any] | None = None,
    tick_labels_offset: int = 6,
    spine_style: dict[str, Any] | None = None,
    padding: float = 15.0,
    expand_margin: None | int | tuple[int, int, int, int] = None,
    scale: float = 1.0,
    formatter: str | Callable[[float], str] | None = None,
    precision: int = 6,
    trim: Literal["k", ".", "0", "-"] = "-",
    domain_override: tuple[float, float] | None = None,
    mark: ToyTreeMark | None = None,
    align: bool = True,
) -> Cartesian:
    """Add a tree scale bar with an optional internal domain override."""
    align = _validate_scale_align(align)
    if mark is None:
        mark = get_last_toytree_mark_for_tree(axes, tree)
    else:
        render_targets = axes._scenegraph.targets(axes, "render")
        if mark not in render_targets:
            raise ToytreeError("mark must be rendered on the provided axes.")
        assert_tree_matches_mark(tree, mark)
    _install_companion_add_mark_hook(axes)

    reused_sync = _prepare_axes_for_companion_update(axes, expand_margin)
    scale_axes = get_toytree_scale_cartesian(axes, mark=mark, create=True)
    scale_axes._toytree_scale_align = align
    spec = mark.get_companion_scale_spec(
        axes,
        axis=axis,
        padding=padding,
        domain_override=domain_override,
    )
    _configure_companion_scale_axes(
        axes,
        scale_axes,
        mark,
        spec,
        scale=scale,
        tick_locations=tick_locations,
        formatter=formatter,
        precision=precision,
        trim=trim,
        label=label,
        label_center=label_center,
        label_style=label_style,
        label_offset=label_offset,
        show_spine=show_spine,
        show_ticks=show_ticks,
        show_tick_labels=show_tick_labels,
        ticks_near=ticks_near,
        ticks_far=ticks_far,
        spine_style=spine_style,
        ticks_style=ticks_style,
        tick_labels_style=tick_labels_style,
        tick_labels_offset=tick_labels_offset,
    )
    if not reused_sync:
        _sync_tree_scale_axes_finalized(axes, skip_mark=mark)
        _sync_mark_scale_axes_finalized(axes)
    _align_companion_scale_axes(axes)
    _record_companion_sync_token(axes)
    return axes


@add_subpackage_method(AnnotationAPI)
def add_axes_scale_bar_to_tree(
    tree: ToyTree,
    axes: Cartesian,
    show_spine: bool = True,
    show_ticks: bool = True,
    show_tick_labels: bool = True,
    label: str | None = None,
    label_center: Literal["axis", "spine"] = "spine",
    label_style: dict[str, Any] | None = None,
    label_offset: int | None = None,
    tick_locations: Sequence[float] | None = None,
    ticks_near: int = 0,
    ticks_far: int = 5,
    ticks_style: dict[str, Any] | None = None,
    tick_labels_style: dict[str, Any] | None = None,
    tick_labels_offset: int = 6,
    spine_style: dict[str, Any] | None = None,
    padding: float = 15.0,
    expand_margin: None | int | tuple[int, int, int, int] = None,
    scale: float = 1.0,
    formatter: str | Callable[[float], str] | None = None,
    precision: int = 6,
    trim: Literal["k", ".", "0", "-"] = "-",
    align: bool = True,
) -> Cartesian:
    """Add or update a tree-depth scale bar on companion axes.

    Parameters
    ----------
    axes : Cartesian
        Host axes containing a rendered ``ToyTreeMark``.
    show_spine : bool, default=True
        Show the scale-bar spine line.
    show_ticks : bool, default=True
        Show tick marks on the active scale axis.
    show_tick_labels : bool, default=True
        Show tick labels on the active scale axis.
    label : str or None, default=None
        Optional label text for the scale bar.
    label_center : {"axis", "spine"}, default="spine"
        Center the label on the full axis length or only on the visible spine.
    label_style : dict[str, Any] or None, default=None
        Style overrides applied to the axis label text.
    label_offset : int or None, default=None
        Pixel offset for the label. Positive values move it outward.
    tick_locations : Sequence[float] or None, default=None
        Explicit tick locations in tree units. Values outside the tree-depth
        domain are clipped to the nearest endpoint. If omitted, ticks are
        chosen automatically from the visible tree-depth domain. Circular and
        fan layouts use only one visible half-domain, and their tick locations
        are measured outward from zero on that selected side.
    ticks_near : int, default=0
        Tick length in pixels on the near side of the spine.
    ticks_far : int, default=5
        Tick length in pixels on the far side of the spine.
    ticks_style : dict[str, Any] or None, default=None
        Style overrides applied to tick marks.
    tick_labels_style : dict[str, Any] or None, default=None
        Style overrides applied to tick-label text.
    tick_labels_offset : int, default=6
        Pixel offset between tick marks and tick labels.
    spine_style : dict[str, Any] or None, default=None
        Style overrides applied to the visible spine line.
    padding : float, default=15.0
        Minimum pixel gap between the rendered tree and its scale bar.
        Shared alignment may increase this gap.
    expand_margin : int or tuple[int, int, int, int] or None, default=None
        Optional additive expansion of host-axes whitespace margins. Use this
        when the local gap would otherwise run into the canvas margin.
    scale : float, default=1.0
        Positive factor that divides displayed tick-label values.
    formatter : str or Callable[[float], str] or None, default=None
        Optional formatter for displayed tick labels.
    precision : int, default=6
        Precision used for default numeric label formatting.
    trim : {"k", ".", "0", "-"}, default="-"
        Trimming mode used for default numeric label formatting.

    align : bool, default=True
        Share an outer baseline with other aligned rulers on the host axes.
        Horizontal rulers share a row, vertical rulers a column. The common
        position preserves every ruler's minimum padding. False keeps this
        ruler at its own local padding and excludes it from the group.

    Returns
    -------
    Cartesian
        The input host axes. The host remains responsible for fitting the
        union of visible tree content, annotation marks, and later host data
        marks, while the companion axes renders only the tree scale bar. The
        scale-bar domain is fixed by the tree depth shown in the drawing.
        Circular full-circle layouts render only the positive half of the
        chosen companion axis, while circular fan layouts render the longer
        positive or negative half; negative-side fan labels are displayed as
        positive outward distances. Tick locations are generated automatically
        from that visible domain unless ``tick_locations`` is provided
        explicitly, in which case out-of-domain values are clipped to the
        visible domain endpoints.

    Raises
    ------
    ToytreeError
        If ``padding`` or ``scale`` is invalid.
    ValueError
        If ``expand_margin`` is invalid.
    """
    return _add_axes_scale_bar_impl(
        tree=tree,
        axes=axes,
        show_spine=show_spine,
        show_ticks=show_ticks,
        show_tick_labels=show_tick_labels,
        label=label,
        label_center=label_center,
        label_style=label_style,
        label_offset=label_offset,
        tick_locations=tick_locations,
        ticks_near=ticks_near,
        ticks_far=ticks_far,
        ticks_style=ticks_style,
        tick_labels_style=tick_labels_style,
        tick_labels_offset=tick_labels_offset,
        spine_style=spine_style,
        padding=padding,
        expand_margin=expand_margin,
        scale=_validate_scale_factor(scale, "tree"),
        formatter=formatter,
        precision=precision,
        trim=trim,
        align=align,
    )


@add_subpackage_method(AnnotationAPI)
def add_axes_scale_bar_to_mark(
    tree: ToyTree,
    axes: Cartesian,
    mark: Mark,
    show_spine: bool = True,
    show_ticks: bool = True,
    show_tick_labels: bool = True,
    label: str | None = None,
    label_center: Literal["axis", "spine"] = "spine",
    label_style: dict[str, Any] | None = None,
    label_offset: int | None = None,
    tick_locations: Sequence[float] | None = None,
    ticks_near: int = 0,
    ticks_far: int = 5,
    ticks_style: dict[str, Any] | None = None,
    tick_labels_style: dict[str, Any] | None = None,
    tick_labels_offset: int = 6,
    spine_style: dict[str, Any] | None = None,
    padding: float = 15.0,
    expand_margin: None | int | tuple[int, int, int, int] = None,
    scale: float = 1.0,
    formatter: str | Callable[[float], str] | None = None,
    precision: int = 6,
    trim: Literal["k", ".", "0", "-"] = "-",
    align: bool = True,
) -> Cartesian:
    """Add or update a scale bar for a scale-capable annotation mark.

    Parameters
    ----------
    axes : Cartesian
        Host axes containing the target annotation mark.
    mark : Mark
        Rendered mark to scale. This can be a scale-capable annotation mark
        or a rendered ``ToyTreeMark`` for exact per-tree targeting on shared
        host axes.
    show_spine : bool, default=True
        Show the scale-bar spine line.
    show_ticks : bool, default=True
        Show tick marks on the active scale axis.
    show_tick_labels : bool, default=True
        Show tick labels on the active scale axis.
    label : str or None, default=None
        Optional label text for the scale bar.
    label_center : {"axis", "spine"}, default="spine"
        Center the label on the full axis length or only on the visible spine.
    label_style : dict[str, Any] or None, default=None
        Style overrides applied to the axis label text.
    label_offset : int or None, default=None
        Pixel offset for the label. Positive values move it outward.
    tick_locations : Sequence[float] or None, default=None
        Explicit tick locations in mark-value units. Values outside the mark
        data domain are clipped to the nearest endpoint. If omitted, ticks
        are chosen automatically from the mark data domain.
    ticks_near : int, default=0
        Tick length in pixels on the near side of the spine.
    ticks_far : int, default=5
        Tick length in pixels on the far side of the spine.
    ticks_style : dict[str, Any] or None, default=None
        Style overrides applied to tick marks.
    tick_labels_style : dict[str, Any] or None, default=None
        Style overrides applied to tick-label text.
    tick_labels_offset : int, default=6
        Pixel offset between tick marks and tick labels.
    spine_style : dict[str, Any] or None, default=None
        Style overrides applied to the visible spine line.
    padding : float, default=15.0
        Minimum pixel gap between the target mark and its ruler.
        Shared alignment can move this and other participating rulers
        farther outward to preserve every requested gap. With align=False,
        padding controls only this ruler's local placement.
    expand_margin : int or tuple[int, int, int, int] or None, default=None
        Optional additive expansion of host-axes whitespace margins. Use this
        to create more canvas room for the shifted mark scale bar.
    scale : float, default=1.0
        Positive factor that divides displayed tick-label values.
    formatter : str or Callable[[float], str] or None, default=None
        Optional formatter for displayed tick labels.
    precision : int, default=6
        Precision used for default numeric label formatting.
    trim : {"k", ".", "0", "-"}, default="-"
        Trimming mode used for default numeric label formatting.

    align : bool, default=True
        Share an outer baseline with other aligned rulers on the host axes.
        Horizontal rulers share a row, vertical rulers a column. The common
        position preserves every ruler's minimum padding. False keeps this
        ruler at its own local padding and excludes it from the group.

    Returns
    -------
    Cartesian
        The input host axes. The host remains responsible for fitting the
        union of visible tree content, annotation marks, and later host data
        marks, while the companion axes renders only the mark scale bar. The
        scale-bar domain is fixed by the mark's value data, and tick
        locations are generated automatically unless ``tick_locations`` is
        provided explicitly, in which case out-of-domain values are clipped to
        the domain endpoints.

    Raises
    ------
    ToytreeError
        If ``mark`` is unsupported, is not rendered on ``axes``, or if
        ``scale`` / ``padding`` is invalid.
    ValueError
        If ``expand_margin`` is invalid.
    """
    align = _validate_scale_align(align)
    render_targets = axes._scenegraph.targets(axes, "render")
    if mark not in render_targets:
        raise ToytreeError("mark must be rendered on the provided axes.")
    if isinstance(mark, ToyTreeMark):
        return _add_axes_scale_bar_impl(
            tree=tree,
            axes=axes,
            mark=mark,
            show_spine=show_spine,
            show_ticks=show_ticks,
            show_tick_labels=show_tick_labels,
            label=label,
            label_center=label_center,
            label_style=label_style,
            label_offset=label_offset,
            tick_locations=tick_locations,
            ticks_near=ticks_near,
            ticks_far=ticks_far,
            ticks_style=ticks_style,
            tick_labels_style=tick_labels_style,
            tick_labels_offset=tick_labels_offset,
            spine_style=spine_style,
            padding=padding,
            expand_margin=expand_margin,
            scale=_validate_scale_factor(scale, "tree"),
            formatter=formatter,
            precision=precision,
            trim=trim,
            align=align,
        )

    # Get the rendered tree mark associated with this Tree on these axes.
    tmark = get_last_toytree_mark_for_tree(axes, tree)
    assert_tree_matches_mark(tree, tmark)
    if (
        getattr(tmark, "_toytree_source_tree", tree) is not tree
        or getattr(mark, "_toytree_source_tree", tree) is not tree
    ):
        raise ToytreeError("mark must belong to the supplied tree.")
    if isinstance(mark, AnnotationTipPathMark):
        raise ToytreeError("Tip-path marks do not support companion scale axes.")
    if not hasattr(mark, "get_companion_scale_spec"):
        raise ToytreeError("mark does not define companion scale metadata.")

    # validate scale arg is numeric
    scale = _validate_scale_factor(scale, "mark")

    reused_sync = _prepare_axes_for_companion_update(axes, expand_margin)

    # get specifications for the companion scale
    spec = mark.get_companion_scale_spec(
        axes,
        padding=padding,
    )

    # lambda func that returns bounds of the data on the Mark
    # that are relevant to the scale bar only.
    mark_bounds = spec.bounds_getter()

    # create a new companion Cartesian for showing the scale bar
    scale_axes = get_mark_scale_cartesian(
        axes,
        mark,
        create=True,
        bounds_getter=spec.bounds_getter,
        bounds=mark_bounds,
    )

    scale_axes._toytree_scale_align = align

    # wrap ``add_mark`` so later marks will refresh the companions
    _install_companion_add_mark_hook(axes)

    # set style specifications on the companion scale bar
    _configure_companion_scale_axes(
        axes,
        scale_axes,
        mark,
        spec,
        scale=scale,
        tick_locations=tick_locations,
        formatter=formatter,
        precision=precision,
        trim=trim,
        label=label,
        label_center=label_center,
        label_style=label_style,
        label_offset=label_offset,
        show_spine=show_spine,
        show_ticks=show_ticks,
        show_tick_labels=show_tick_labels,
        ticks_near=ticks_near,
        ticks_far=ticks_far,
        spine_style=spine_style,
        ticks_style=ticks_style,
        tick_labels_style=tick_labels_style,
        tick_labels_offset=tick_labels_offset,
        bounds=mark_bounds,
    )

    if not reused_sync:
        # if a tree companion exists update it
        _sync_tree_scale_axes_finalized(axes)

        # if >=1 mark companions exist update them
        _sync_mark_scale_axes_finalized(axes, skip_mark=mark)

    # if both exist make them align visually
    _align_companion_scale_axes(axes)
    _record_companion_sync_token(axes)
    return axes
