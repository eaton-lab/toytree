"""Shared validation for annotation styles and scalar pixel controls."""

from numbers import Real

import numpy as np
import toyplot.units

from toytree.drawing.src.validation.validate_data import validate_numeric
from toytree.utils import ToytreeError


def _finite_number(value, name):
    """Validate scalar pixel controls without accepting Booleans as numbers."""
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, Real)
        or not np.isfinite(value)
    ):
        raise ToytreeError(f"{name} must be a finite number.")
    return float(value)


def _check_style(style):
    """Validate numeric CSS controls after normalizing style aliases."""
    for key in ("stroke-width", "font-size"):
        if key in style and style[key] is not None:
            number = toyplot.units.convert(style[key], "px", default="px")
            if _finite_number(number, key) < 0:
                raise ToytreeError(f"{key} must be nonnegative.")
    for key in ("fill-opacity", "stroke-opacity"):
        if key in style and style[key] is not None:
            if not 0 <= _finite_number(style[key], key) <= 1:
                raise ToytreeError(f"{key} must lie between zero and one.")


def _annotation_numeric(tree, key, value, size):
    """Validate numeric annotation values before applying a display mask."""
    if key in ("bar_min", "bar_max") and isinstance(value, str):
        value = tree.get_node_data(value).to_numpy()
    if value is not None and not (
        isinstance(value, str)
        or (isinstance(value, tuple) and value and isinstance(value[0], str))
    ):
        raw = np.asarray(value)
        if raw.ndim > 1 or raw.dtype.kind not in "iuf" or not raw.size:
            raise ToytreeError(
                f"{key} requires a numeric scalar or one-dimensional array."
            )
        if raw.ndim == 0:
            value = float(raw)
    arr = validate_numeric(tree, key=key, size=size, style={key: value})
    if arr is None or arr.ndim != 1 or not np.isfinite(arr).all():
        raise ToytreeError(f"{key} values must be finite and one-dimensional.")
    if key in ("size", "opacity") and np.any(arr < 0):
        raise ToytreeError(f"{key} values must be nonnegative.")
    if key == "opacity" and np.any(arr > 1):
        raise ToytreeError("opacity values must lie between zero and one.")
    return arr.copy()


def _resolve_tip_opacity(tree, style, opacity, paint):
    """Resolve scalar or per-tip opacity, preserving scalar SVG styling.

    Explicit values replace the matching fill/stroke style property. Arrays
    belong to the mark, so later edits to the caller's input cannot change it.
    """
    style = dict(style)
    _check_style(style)
    if opacity is None:
        return style, None
    values = _annotation_numeric(tree, "opacity", opacity, tree.ntips)
    key = f"{paint}-opacity"
    if np.isscalar(opacity):
        style[key] = float(values[0])
        return style, None
    style.pop(key, None)
    return style, values
