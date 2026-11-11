"""Lightweight layout parsing for Python drawing and figure instructions."""

import re

from toytree.utils.src.exceptions import ToytreeError

UNROOTED_ALIASES = tuple("unrooted"[:i] for i in range(2, 9))
LAYOUT_PATTERN = (
    r"^\s*(?:[rRlLuUdDcC]|[uU][nN](?:[rR](?:[oO](?:[oO](?:[tT](?:[eE](?:[dD])?)?)?)?)?)?"
    r"|[cC]\s*[+]?[0-9]+\s*(?:-\s*[+]?[0-9]+)?)\s*$"
)


def parse_circular_layout(layout):
    """Return start, unwrapped end, span and full-circle status.

    Accept integer spans in (0, 360], or nonnegative start/end angles with
    unequal endpoints. Wrapped intervals retain the existing circular rules.
    """
    msg = "circular style malformed; use c, c90, or c0-180 with span in (0, 360]"
    if not isinstance(layout, str):
        raise ToytreeError(msg)
    layout = layout.strip().lower()
    if not re.fullmatch(r"c\s*(?:[+]?[0-9]+\s*(?:-\s*[+]?[0-9]+)?)?", layout):
        raise ToytreeError(msg)
    angles = layout[1:].strip()
    start, span = 0, 360
    if angles:
        if "-" not in angles:
            span = int(angles)
        else:
            first, last = map(int, angles.split("-"))
            if first == last:
                raise ToytreeError(msg)
            start = first % 360
            span = last - first
            if span <= 0:
                span = span % 360 or 360
    if not 0 < span <= 360:
        raise ToytreeError(msg)
    return start, start + span, span, span == 360


def normalize_layout(layout):
    """Normalize a resolved layout; draw(layout=None) inherits its base style."""
    if isinstance(layout, str):
        key = layout.strip().lower()
        if key in {"r", "l", "u", "d"}:
            return key
        if key in UNROOTED_ALIASES:
            return "unrooted"
        if key.startswith("c"):
            parse_circular_layout(key)
            return key
    raise ToytreeError(
        f"Unknown layout {layout!r}; use r/l/u/d, c/cN/cA-B, or unrooted (un)."
    )
