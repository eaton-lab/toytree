"""Geometry and input conventions for optional root stems."""

import numpy as np

from toytree.utils import ToytreeError


def stem_length(tree, style):
    """Return the visible stem length without changing tree data."""
    if not isinstance(style.root_stem, (bool, np.bool_)):
        raise ToytreeError("root_stem must be Boolean.")
    if not style.root_stem or style.layout.startswith("unroot"):
        return 0.0
    value = tree.treenode.dist
    if not np.isfinite(value) or value < 0:
        raise ToytreeError("Root stem distance must be finite and nonnegative.")
    return float(value) if style.use_edge_lengths else float(value > 0)


def circular_center(mark):
    """Return the radial origin, which need not be the root node."""
    return np.asarray(getattr(mark, "layout_center", mark.ntable[-1]), dtype=float)


def has_short_vector(value, nnodes):
    """Identify explicit edge-only vectors, excluding mapping syntax."""
    if value is None or isinstance(value, (str, dict)):
        return False
    if isinstance(value, tuple) and value and isinstance(value[0], str):
        return False
    arr = np.asarray(value)
    return arr.ndim > 0 and len(arr) == nnodes - 1


def explicit_root_mask(mask, nnodes):
    """Only a full mask or an enabled root tuple explicitly selects a stem."""
    if isinstance(mask, tuple):
        return len(mask) == 3 and bool(mask[2])
    if isinstance(mask, (list, np.ndarray)):
        arr = np.asarray(mask)
        return arr.ndim == 1 and len(arr) == nnodes and bool(arr[-1])
    return False


def color_vector(value):
    """Exclude scalar RGB/RGBA colors from edge-vector length checks."""
    from toytree.color import ToyColor

    if value is None or isinstance(value, (str, dict)):
        return None
    if isinstance(value, tuple) and value and isinstance(value[0], str):
        return None
    return None if isinstance(ToyColor.color_expander(value), ToyColor) else value


def annotation_count(tree, mark, mask, *values):
    """Return edge slots including a stem only when explicitly supplied."""
    include = (
        getattr(mark, "stem_coords", None) is not None
        and explicit_root_mask(mask, tree.nnodes)
        and not any(has_short_vector(v, tree.nnodes) for v in values)
    )
    return tree.nnodes if include else tree.nnodes - 1


def edge_midpoints(mark):
    """Return normal edge midpoints followed by an optional stem midpoint."""
    from toytree.layout.src.get_edge_midpoints import get_edge_midpoints

    coords = get_edge_midpoints(
        mark.etable,
        mark.ntable,
        mark.layout,
        mark.edge_type,
        center=circular_center(mark),
    )[:-1]
    if getattr(mark, "stem_coords", None) is not None:
        coords = np.vstack([coords, mark.stem_coords.mean(axis=0)])
    return coords
