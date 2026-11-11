"""Add probability or proportion pies at nodes and branch midpoints."""

from typing import Mapping, Sequence, TypeVar, Union

import numpy as np
import pandas as pd

from toytree.annotate.src._shared.style import _annotation_numeric, _finite_number
from toytree.annotate.src.add_edge_markers import _coerce_edge_mask, _coerce_edge_values
from toytree.annotate.src.add_node_markers import _node_drawing, _node_mask
from toytree.color import ToyColor
from toytree.core import ToyTree
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.data import get_color_mapped_values
from toytree.data._src.expand_node_mapping import expand_node_mapping
from toytree.data._src.metadata import metadata_from_data
from toytree.drawing import Cartesian, Mark
from toytree.drawing.src.axes.lifecycle import invalidate_cartesian_fit_cache
from toytree.drawing.src.geometry.root_stem import annotation_count, edge_midpoints
from toytree.drawing.src.marks.mark_pie import PieChartMark
from toytree.drawing.src.validation.validate_data import validate_numeric

Color = TypeVar("Color", str, tuple, np.ndarray)
__all__ = ["add_node_pie_markers", "add_edge_pie_markers"]


def validate_pie_data(tree, data, mask=None, *, size=None, ncategories=None):
    """Validate finite nonnegative proportions on selected nodes or edges.

    Arrays retain index order. Mappings may omit unselected nodes. One
    probability per row expands to (p, 1-p); rows are never renormalized.
    """
    size = tree.nnodes if size is None else size
    show = np.ones(size, dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
    if show.shape != (size,):
        raise ValueError("pie mask must match the number of nodes or edges.")
    if isinstance(data, pd.Series):
        data = data.to_dict()
    if isinstance(data, Mapping):
        mapping = expand_node_mapping(tree, dict(data))
        rows = {}
        ncols = None
        for idx in np.flatnonzero(show):
            value = mapping.get(tree[int(idx)])
            if value is None:
                raise ValueError("pie data must include every selected node or edge.")
            row = np.asarray(value, dtype=float)
            if row.ndim == 0:
                row = np.array([row.item(), 1 - row.item()])
            if row.ndim != 1 or not row.size:
                raise ValueError(
                    "each pie must contain a one-dimensional probability vector."
                )
            if ncols is not None and row.size != ncols:
                raise ValueError("all pies must have the same number of categories.")
            ncols = row.size
            rows[idx] = row
        if ncols is None and ncategories is None and mapping:
            first = np.asarray(next(iter(mapping.values())), dtype=float)
            ncols = 2 if first.ndim == 0 else first.size
        arr = np.full((size, ncols or ncategories or 2), np.nan)
        for idx, row in rows.items():
            arr[idx] = row
    else:
        arr = np.asarray(data, dtype=float)
        allowed = (size, tree.nnodes) if size == tree.nnodes - 1 else (size,)
        if arr.ndim not in (1, 2) or arr.shape[0] not in allowed:
            raise ValueError(f"pie data must have {size} rows in index order.")
        arr = arr[:size].copy()
        if arr.ndim == 1:
            arr = np.column_stack([arr, 1 - arr])
        if not arr.shape[1]:
            raise ValueError("pie data must contain at least one category.")
    selected = arr[show]
    if not np.isfinite(selected).all() or (selected < 0).any():
        raise ValueError("selected pie values must be finite and nonnegative.")
    if not np.allclose(selected.sum(axis=1), 1, rtol=1e-7, atol=1e-8):
        raise ValueError("selected pie rows must sum to 1.")
    return arr


def _add_pies(
    tree,
    axes,
    data,
    size,
    colors,
    ostroke,
    ostroke_width,
    istroke,
    istroke_width,
    rotate,
    mask,
    xshift,
    yshift,
    *,
    edge,
):
    """Share validated palettes and rendering controls across pie annotations."""
    drawing = _node_drawing(tree, axes, xshift, yshift, None)
    count = annotation_count(tree, drawing, mask, data, size) if edge else tree.nnodes
    show = _coerce_edge_mask(tree, mask, count) if edge else _node_mask(tree, mask)
    for name, val in (
        ("ostroke_width", ostroke_width),
        ("istroke_width", istroke_width),
    ):
        if _finite_number(val, name) < 0:
            raise ValueError(f"{name} must be nonnegative.")
    rotate = _finite_number(rotate, "rotate")
    ToyColor(ostroke)
    ToyColor(istroke)
    feature = data if isinstance(data, str) else None
    if feature is not None:
        data = tree.get_node_data(feature)
    metadata = metadata_from_data(data) or {}
    labels = metadata.get("state_labels")
    if labels is None and isinstance(data, pd.DataFrame):
        labels = list(data.columns)
    values = validate_pie_data(
        tree,
        data,
        show,
        size=count,
        ncategories=None if labels is None else len(labels),
    )
    if labels is not None and len(labels) != values.shape[1]:
        raise ValueError(
            "pie state_labels must match the number of probability columns."
        )
    labels = list(range(values.shape[1])) if labels is None else list(labels)
    if colors is None:
        colors = "Set2" if edge else "Spectral"
    if isinstance(colors, (list, tuple, np.ndarray)):
        palette = np.array([ToyColor(c) for c in colors])
    else:
        palette_values = pd.Series(labels)
        # Retain column order even when state names sort differently.
        palette_values.attrs["metadata"] = {"state_labels": tuple(labels)}
        palette = np.asarray(get_color_mapped_values(palette_values, colors))
    if palette.ndim != 1 or len(palette) != values.shape[1]:
        raise ValueError("colors must contain one color per pie category.")
    if edge:
        sizes = _coerce_edge_values(tree, "size", size, validate_numeric, count)
        coords = edge_midpoints(drawing)[:count]
    else:
        sizes = _annotation_numeric(tree, "size", size, count)
        coords = drawing.ntable
    if not show.any():
        return None
    mark = PieChartMark(
        coordinates=coords[show],
        data=values[show].copy(),
        sizes=sizes[show].copy(),
        colors=palette.copy(),
        ostroke=ostroke,
        ostroke_width=ostroke_width,
        istroke=istroke,
        istroke_width=istroke_width,
        rotate=rotate,
        xshift=xshift,
        yshift=yshift,
    )
    categories = [str(label) for label in labels]
    mark._toytree_source_tree = tree
    mark._color_mapping = {
        "categorical": True,
        "categories": categories,
        "values": np.array(categories),
        "missing": np.zeros(len(categories), dtype=bool),
        "colors": palette.copy(),
        "feature": feature,
    }
    mark._legend_shape = "o"
    axes.add_mark(mark)
    invalidate_cartesian_fit_cache(axes)
    return mark


@add_subpackage_method(AnnotationAPI)
def add_node_pie_markers(
    tree: ToyTree,
    axes: Cartesian,
    data: Union[np.ndarray, Sequence, Mapping],
    size: Union[int, Sequence[int]] = 10,
    colors: Union[Sequence[Color], Color] = None,
    ostroke: Color = "#262626",
    ostroke_width: float = 1.5,
    istroke: Color = "#262626",
    istroke_width: float = 0.0,
    rotate: int = -45,
    mask: Union[bool, np.ndarray, tuple] = False,
    xshift: int = 0,
    yshift: int = 0,
) -> Mark | None:
    """Return a toyplot Mark of node pie markers added to a tree plot.

    This adds node markers to the rendered tree associated with ``tree``
    on the Cartesian axes. The shape, size, color, and style of markers
    can be modified. Pass the returned mark to
    ``add_legend_from_annotation_marker`` for a legend with one filled circle
    per pie category. Legend entries retain the original column/color order,
    including categories with zero weight. State labels are read from feature
    or pandas metadata; unlabeled data use ``"0"``, ``"1"``, ... . The legend's
    ``labels`` argument can replace display names without changing their order.
    Returns None when no nodes are selected.

    Parameters
    ----------
    axes: Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    data: numpy.ndarray, Sequence, Mapping, or str
        Array / sequence of shape (nnodes, ncategories) with rows summing to 1,
        or a mapping of node queries -> category weights. A str is treated
        as a node feature name. Only selected rows must be finite,
        nonnegative and sum to one. Unselected mapping entries may be omitted.
        A one-dimensional array expands each value p to (p, 1-p).
    size: int or Sequence[int]
        Size of markers as single int or Sequence of ints, in px units.
    colors: None, str, tuple, or array, or Sequence
        Sequence of colors for each category/trait or the name of a colormap.
    ostroke: Color
        Color of the stroke on the outside of the Mark.
    ostroke_width: float
        Width of the stroke on the outside of the Mark
    istroke: Color
        Color of the stroke on the inside of the Mark between wedges.
    istroke_width: float
        Width of the stroke on the inside of the Mark between wedges.
    rotate: int
        Rotate the starting point of the wedges.
    mask: bool, np.ndarray, or tuple
        False shows all; None shows internal nodes (and the root for node
        pies); True hides all. Boolean arrays use True to show an entry.
        Tuples select (tips, internal, root).
    xshift: int
        Shift marker horizontally by px units (+=right, -=left).
    yshift: int
        Shift marker vertically by px units (+=down, -=up).

    Example
    -------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()

    >>> # generate random pie-like (proportion) data array
    >>> import numpy as np
    >>> ncategories = 3
    >>> arr = np.random.random(size=(tree.nnodes, ncategories))
    >>> arr = (arr.T / arr.sum(axis=1)).T

    >>> # add pie charts to all internal Nodes
    >>> tree.annotate.add_node_pie_markers(
    >>>     axes=axes, data=arr, size=20, mask=(0, 1, 1),
    >>>     istroke_width=0.75, istroke="black", rotate=-45,
    >>> )
    """
    return _add_pies(
        tree,
        axes,
        data,
        size,
        colors,
        ostroke,
        ostroke_width,
        istroke,
        istroke_width,
        rotate,
        mask,
        xshift,
        yshift,
        edge=False,
    )


@add_subpackage_method(AnnotationAPI)
def add_edge_pie_markers(
    tree: ToyTree,
    axes: Cartesian,
    data: Union[np.ndarray, Sequence, Mapping],
    size: Union[int, Sequence[int]] = 10,
    colors: Union[Sequence[Color], Color] = None,
    ostroke: Color = "#262626",
    ostroke_width: float = 1.5,
    istroke: Color = "#262626",
    istroke_width: float = 0.0,
    rotate: int = -45,
    mask: Union[bool, np.ndarray, tuple] = False,
    xshift: int = 0,
    yshift: int = 0,
) -> Mark | None:
    """Return a toyplot Mark of edge pie markers added to a tree plot.

    This adds edge pie chart markers to the rendered tree associated
    with ``tree`` on the Cartesian axes. All non-root child edges are
    eligible, including both root-adjacent branches. Arrays may have nnodes
    or nnodes - 1 rows. A visible stem uses its midpoint and requires an
    explicitly enabled root mask and a supplied root data row. Category order and colors
    are retained for add_legend_from_annotation_marker. Returns None when
    no edges are selected.

    Parameters
    ----------
    axes: Cartesian
        A toyplot Cartesian axes object containing a tree drawing.
    data: numpy.ndarray, Sequence, Mapping, or str
        Array / sequence of shape (nnodes, ncategories) with rows summing to 1,
        or a mapping of node queries -> category weights. A str is treated
        as a node feature name. Only selected rows must be finite,
        nonnegative and sum to one. Unselected mapping entries may be omitted.
        A one-dimensional array expands each value p to (p, 1-p).
    size: int or Sequence[int]
        Size of markers as single int or Sequence of ints, in px units.
    colors: None, str, tuple, or array, or Sequence
        Color for each category/trait or the name of a colormap.
    ostroke: Color
        Color of the stroke on the outside of the Mark.
    ostroke_width: float
        Width of the stroke on the outside of the Mark
    istroke: Color
        Color of the stroke on the inside of the Mark between wedges.
    istroke_width: float
        Width of the stroke on the inside of the Mark between wedges.
    rotate: int
        Rotate the starting point of the wedges.
    mask: bool, np.ndarray, or tuple
        False shows all; None shows internal nodes (and the root for node
        pies); True hides all. Boolean arrays use True to show an entry.
        Tuples select (tips, internal, root).
    xshift: int
        Shift marker horizontally by px units (+=right, -=left).
    yshift: int
        Shift marker vertically by px units (+=down, -=up).

    Example
    -------
    >>> tree = toytree.rtree.unittree(6, seed=123)
    >>> canvas, axes, m0 = tree.draw()

    >>> # generate random pie-like (proportion) data array
    >>> import numpy as np
    >>> ncategories = 3
    >>> arr = np.random.random(size=(tree.nnodes, ncategories))
    >>> arr = (arr.T / arr.sum(axis=1)).T

    >>> # add pie charts to all internal Nodes
    >>> tree.annotate.add_edge_pie_markers(
    >>>     axes=axes, data=arr, size=20, mask=False,
    >>>     istroke_width=0.75, istroke="black", rotate=-45,
    >>> )
    """
    return _add_pies(
        tree,
        axes,
        data,
        size,
        colors,
        ostroke,
        ostroke_width,
        istroke,
        istroke_width,
        rotate,
        mask,
        xshift,
        yshift,
        edge=True,
    )
