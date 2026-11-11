"""Internal shared validation and placement for annotation keys."""

from collections.abc import Mapping
from copy import deepcopy

import numpy as np

from toytree.annotate.src._shared.checks import get_last_toytree_mark_for_tree
from toytree.drawing.src.axes.lifecycle import (
    finalize_cartesian_with_tip_bar_domains,
    invalidate_cartesian_fit_cache,
)
from toytree.drawing.src.axes.scale_bar import (
    _install_host_fit_invalidation_add_mark_hook,
)
from toytree.drawing.src.marks.mark_annotation_key import (
    AnnotationKeyMark,
    primitive_bounds,
)
from toytree.drawing.src.validation.validate_utils import substyle_dict_to_css_dict

TEXT_STYLE = {
    "font-family": "helvetica",
    "font-size": 12,
    "fill": "#292724",
    "stroke": "none",
}


def finite(value, name, *, positive=False, nonnegative=False):
    """Validate one finite pixel or data quantity."""
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite number.") from exc
    if (
        not np.isfinite(result)
        or (positive and result <= 0)
        or (nonnegative and result < 0)
    ):
        raise ValueError(
            f"{name} must be finite"
            + (
                " and positive."
                if positive
                else " and nonnegative."
                if nonnegative
                else "."
            )
        )
    return result


def css(style, defaults):
    """Copy and normalize a key style without modifying caller data."""
    if style is not None and not isinstance(style, Mapping):
        raise TypeError("style arguments must be mappings or None.")
    result = dict(defaults)
    result.update(substyle_dict_to_css_dict(dict(style or {})))
    if "stroke-width" in result:
        result["stroke-width"] = finite(
            result["stroke-width"], "stroke-width", nonnegative=True
        )
    return result


def resolve_side(tmark, side):
    """Translate a linear tree-relative side into a physical screen side."""
    physical = {"left", "right", "top", "bottom"}
    if side in physical:
        return side
    if tmark.layout not in "rlud":
        raise ValueError(
            "Circular / unrooted trees require a screen side: "
            "left, right, top, or bottom."
        )
    tips = {"r": "right", "l": "left", "u": "top", "d": "bottom"}[tmark.layout]
    opposite = {"right": "left", "left": "right", "top": "bottom", "bottom": "top"}
    height_side = "top" if tmark.layout in "rl" else "right"
    options = {
        # Name the dimension along the side, consistently for every key.
        # Span runs along the tips; height runs alongside root-to-tip depth.
        "span": tips,
        "span+": tips,
        "span-": opposite[tips],
        "height": height_side,
        "height+": height_side,
        "height-": opposite[height_side],
    }
    if side not in options:
        raise ValueError(
            "side must be height[+/-], span[+/-], left, right, top, or bottom."
        )
    return options[side]


def source_mapping(tree, axes, mark):
    """Validate source ownership and copy its retained color mapping."""
    get_last_toytree_mark_for_tree(axes, tree)
    if mark not in axes._scenegraph.targets(axes, "render"):
        raise ValueError("mark must belong to the supplied Cartesian.")
    if not hasattr(mark, "_toytree_source_tree"):
        raise ValueError(
            "mark has no saved annotation metadata. Recreate it with a supported "
            "feature-mapped annotation (e.g. add_node_markers or add_tip_tiles) "
            "after reloading ToyTree."
        )
    if mark._toytree_source_tree is not tree:
        raise ValueError("mark must annotate the supplied tree.")
    metadata = getattr(mark, "_color_mapping", None)
    if not metadata:
        raise ValueError(
            "mark has no retained feature color mapping. Use a feature-mapped "
            "annotation (e.g. nodes, tips, or edges), or supply an explicit "
            "legend / color scale."
        )
    return deepcopy(metadata)


def add_key(
    tree,
    axes,
    primitives,
    *,
    side,
    position,
    offset,
    gap,
    kind,
    mark_type=AnnotationKeyMark,
    mark_options=None,
):
    """Place a measured key and invalidate and stabilize its host fit."""
    tmark = get_last_toytree_mark_for_tree(axes, tree)
    side = resolve_side(tmark, side)
    offset = np.asarray(offset, dtype=float)
    if offset.shape != (2,) or not np.isfinite(offset).all():
        raise ValueError("offset must be two finite pixel values (right, down).")
    gap = finite(gap, "gap", nonnegative=True)
    bounds = primitive_bounds(primitives)
    left, right, top, bottom = bounds
    shift = np.array([-(left + right) / 2, -(top + bottom) / 2])
    if position is not None:
        anchor = np.asarray(position, dtype=float)
        if anchor.shape != (2,) or not np.isfinite(anchor).all():
            raise ValueError("position must be two finite data coordinates (x, y).")
    else:
        xdom, ydom = tmark.domain("x"), tmark.domain("y")
        anchor = np.array([np.mean(xdom), np.mean(ydom)])
        # Include tree labels and already-present annotations in the clearance.
        index = {"left": 0, "right": 1, "top": 2, "bottom": 3}[side]
        outward = 0.0
        for other in axes._scenegraph.targets(axes, "render"):
            if isinstance(other, AnnotationKeyMark) or not hasattr(other, "extents"):
                continue
            _, ext = other.extents(["x", "y"])
            values = np.asarray(ext[index], dtype=float)
            if values.size:
                outward = max(
                    outward,
                    float(np.max(-values if side in ("left", "top") else values)),
                )
        gap += outward
        if side == "right":
            anchor[0], shift[0] = xdom[1], gap - left
        elif side == "left":
            anchor[0], shift[0] = xdom[0], -gap - right
        elif side == "top":
            anchor[1], shift[1] = ydom[1], -gap - bottom
        else:
            anchor[1], shift[1] = ydom[0], gap - top
    mark = mark_type(anchor, primitives, shift + offset, kind, **(mark_options or {}))
    axes.add_mark(mark)
    invalidate_cartesian_fit_cache(axes)
    finalize_cartesian_with_tip_bar_domains(axes)
    _install_host_fit_invalidation_add_mark_hook(axes)
    return mark
