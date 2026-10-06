#!/usr/bin/env python

"""Map feature values to colors for plotting."""

from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
from typing import Any, Optional, Sequence, TypeVar

import numpy as np
import pandas as pd

from toytree import ToyTree
from toytree.core.apis import add_toytree_method
from toytree.utils.src.exceptions import ToytreeError

ToyTreeType = TypeVar("ToyTreeType")


CMAP_ERROR = """
To find a list of valid colormap names supported by toyplot use:
>>> print(toyplot.color.brewer.names())

You can map feature values to colors by entering (feature, colormap):
>>> tree.draw('c', node_colors=('dist', 'Spectral'))

or, load a colormap as a Map object for finer control:
>>> cmap = toyplot.color.brewer.map('BlueRed', domain_min=0, domain_max=1)
>>> tree.draw('c', node_colors=('dist', cmap))

(See https://toyplot.readthedocs.io/en/stable/colors.html#Color-Maps)\
"""

CATEGORICAL_TOO_FEW_CATEGORIES = """Error in (feature, colormap)
Data contains more unique values than contained in the selected CategoricalMap
colormap. Consider selecting a LinearMap instead, such as 'Spectral'.

(See https://toyplot.readthedocs.io/en/stable/colors.html#Color-Maps)\
"""

PALETTE_TOO_FEW_CATEGORIES = """Error in (feature, colormap)
Data contains more unique values than contained in the selected Palette.
Consider selecting a LinearMap instead, such as 'Spectral'.

(See https://toyplot.readthedocs.io/en/stable/colors.html#Color-Maps)\
"""


@add_toytree_method(ToyTree)
def get_color_mapped_feature(
    tree: ToyTreeType,
    feature: str,
    cmap: str | Any = None,
    domain_min: Optional[float] = None,
    domain_max: Optional[float] = None,
    nan_value: Optional[float] = None,
    tips_only: bool = False,
    reverse: bool = False,
) -> np.ndarray:
    """Return colors mapped from a named tree feature.

    Parameters
    ----------
    tree: ToyTree
        A ToyTree used to extract values when `data` is a feature name.
    feature: str
        Name of a feature to extract from tree nodes.
    cmap: str or toyplot.color.Map
        A toyplot colormap object or a str name of a colormap.
    domain_min: float or None
        If None the domain will be automatically fit to the data min.
    domain_max: float or None
        If None the domain will be automatically fit to the data max.
    nan_value: float or None
        A value to substitute for any missing (NaN) values. If None
        then NaN values will be mapped to 'transparent'.
    tips_only: bool
        If True then data is only projected and returned for tip Nodes.
    reverse: bool
        Reverse the order of the colormap.

    Returns
    -------
    np.ndarray
        Colors mapped to the entered values.

    Raises
    ------
    ToytreeError
        If `feature` is not a str name or does not exist on the tree.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(4).set_node_data("x", [2, 2, 2, 0, 0, 0, 0])
    >>> colors = toytree.data.get_color_mapped_feature(tree, "x", "Set2")
    >>> len(colors) == tree.nnodes
    True
    >>> tip_colors = tree.get_color_mapped_feature("x", "Set2", tips_only=True)
    >>> len(tip_colors) == tree.ntips
    True
    """
    if not isinstance(feature, str):
        raise ToytreeError(
            "get_color_mapped_feature() requires feature as a str name. "
            "Use get_color_mapped_values(data=...) for direct value mapping."
        )
    try:
        if tips_only:
            values = tree.get_tip_data(feature)
        else:
            values = tree.get_node_data(feature)
    except Exception as exc:
        raise ToytreeError(f"feature '{feature}' not in tree.features.") from exc
    return get_color_mapped_values(
        values, cmap, domain_min, domain_max, nan_value, reverse
    )


def get_color_mapped_values(
    data: pd.Series | Sequence[Any],
    cmap: str | Any = None,
    domain_min: Optional[float] = None,
    domain_max: Optional[float] = None,
    nan_value: Optional[float] = None,
    reverse: bool = False,
) -> np.ndarray:
    """Return values mapped to a continuous or discrete color map.

    Parameters
    ----------
    data: pd.Series | Sequence[Any]
        Values to map. If a Series, its index is interpreted as node idx
        labels and values are placed into an array of size max(idx)+1.
        If a Sequence, values are interpreted in positional order.
    cmap: str or toyplot.color.Map
        A toyplot colormap object or a str name of a colormap.
    domain_min: float or None
        If None the domain will be automatically fit to the data min.
    domain_max: float or None
        If None the domain will be automatically fit to the data max.
    nan_value: float or None
        A value to substitute for any missing (NaN) values. If None
        then NaN values will be mapped to 'transparent'.
    reverse: bool
        Reverse the order of the colormap.

    Returns
    -------
    np.ndarray
        Colors mapped to the entered values. Empty input returns an empty array.

    Raises
    ------
    ToytreeError
        If `data` is a plain str or Mapping, if Series index labels are not
        integer-valued, or if colormap input is invalid.

    Examples
    --------
    >>> colors = toytree.data.get_color_mapped_values([2, 2, 2, 0, 0, 0, 0], "Set2")
    >>> len(colors)
    7

    >>> series = pd.Series(["A", "B"], index=[0, 3])
    >>> colors = toytree.data.get_color_mapped_values(series, "Set2")
    >>> len(colors)
    4
    >>> toytree.color.ToyColor(colors[1]) == toytree.color.ToyColor("transparent")
    True

    >>> data = np.array([1.0, np.nan, 2.0])
    >>> colors = toytree.data.get_color_mapped_values(data, "BlueRed")
    >>> toytree.color.ToyColor(colors[1]) == toytree.color.ToyColor("transparent")
    True

    >>> empty = toytree.data.get_color_mapped_values([], "BlueRed")
    >>> len(empty)
    0
    """
    return _map_color_values(data, cmap, domain_min, domain_max, nan_value, reverse)


def _map_color_values(
    data,
    cmap=None,
    domain_min=None,
    domain_max=None,
    nan_value=None,
    reverse=False,
    *,
    metadata=None,
):
    """Map once, optionally retaining a snapshot for annotation keys."""
    if isinstance(data, str):
        raise ToytreeError(
            "get_color_mapped_values() does not accept plain str data. "
            "Use get_color_mapped_feature(tree, data='feature_name', ...)."
        )
    if isinstance(data, Mapping):
        raise ToytreeError(
            "get_color_mapped_values() does not accept Mapping data. "
            "Enter a Series or Sequence."
        )

    from toytree.data._src.metadata import metadata_from_data, validate_feature_values

    source_metadata = metadata_from_data(data) or {}
    state_labels = source_metadata.get("state_labels")
    if source_metadata.get("value_kind") == "probabilities":
        state_labels = None
    values = _coerce_values_data(data)
    if state_labels is not None:
        validate_feature_values(values, source_metadata)
    values = np.asarray(values, dtype=object)
    if values.size == 0:
        return np.array([], dtype=object)

    missing_mask = pd.isna(values)
    valid_mask = ~missing_mask
    if cmap is None:
        cmap = "Spectral"
    cmap_orig = cmap
    if metadata is not None:
        cmap = deepcopy(cmap)
    categories = None

    toyplot = _load_toyplot()
    ToyColor = _load_toycolor()

    if isinstance(cmap, str):
        try:
            cmap = toyplot.color.brewer.map(
                cmap, domain_min=domain_min, domain_max=domain_max, reverse=reverse
            )
        except KeyError:
            try:
                cmap = toyplot.color.linear.map(
                    cmap, domain_min=domain_min, domain_max=domain_max
                )
            except KeyError:
                try:
                    cmap = toyplot.color.diverging.map(
                        cmap,
                        domain_min=domain_min,
                        domain_max=domain_max,
                        reverse=reverse,
                    )
                except KeyError as exc:
                    msg = "Invalid colormap arg for (feature, colormap) input.\n"
                    raise ToytreeError(msg + CMAP_ERROR) from exc

    if not isinstance(cmap, (toyplot.color.Map, toyplot.color.Palette)):
        try:
            cmap = toyplot.color.Palette(cmap, reverse=reverse)
            cmap += toyplot.color.Palette(["transparent"])
        except Exception as exc:
            msg = "Invalid colormap arg for (feature, colormap) input.\n"
            raise ToytreeError(msg + CMAP_ERROR) from exc

    def category_codes(valid_values):
        if state_labels is not None:
            lookup = {value: i for i, value in enumerate(state_labels)}
            return (
                np.asarray([str(v) for v in state_labels], dtype=object),
                np.asarray([lookup[v] for v in valid_values], dtype=int),
            )
        return np.unique(
            np.asarray([str(v) for v in valid_values], dtype=object),
            return_inverse=True,
        )

    if isinstance(cmap, toyplot.color.CategoricalMap):
        valid_values = np.asarray(values[valid_mask], dtype=object)
        if valid_values.size or state_labels is not None:
            categories, valid_codes = category_codes(valid_values)
        else:
            categories = np.array([], dtype=object)
            valid_codes = np.array([], dtype=int)

        if (cmap.domain.max is not None) and (cmap.domain.max < len(categories)):
            raise ToytreeError(CATEGORICAL_TOO_FEW_CATEGORIES)

        if isinstance(cmap_orig, str) and len(categories):
            try:
                cmap = toyplot.color.brewer.map(
                    cmap_orig,
                    count=len(categories),
                    domain_min=domain_min,
                    domain_max=domain_max,
                    reverse=reverse,
                )
            except KeyError:
                cmap = toyplot.color.brewer.map(
                    cmap_orig,
                    count=max(3, len(categories)),
                    domain_min=domain_min,
                    domain_max=domain_max,
                    reverse=reverse,
                )

        cvalues = np.zeros(values.size, dtype=int)
        cvalues[valid_mask] = valid_codes
        colors = cmap.colors(cvalues)

    elif isinstance(cmap, toyplot.color.Palette):
        valid_values = np.asarray(values[valid_mask], dtype=object)
        if valid_values.size or state_labels is not None:
            categories, valid_codes = category_codes(valid_values)
        else:
            categories = np.array([], dtype=object)
            valid_codes = np.array([], dtype=int)

        if len(cmap) < len(categories):
            raise ToytreeError(PALETTE_TOO_FEW_CATEGORIES)

        cvalues = np.zeros(values.size, dtype=int)
        cvalues[valid_mask] = valid_codes
        colors = np.array([cmap.color(int(i)) for i in cvalues])

    else:
        try:
            if state_labels is not None:
                raise TypeError("Declared categorical states use their stored order.")
            cvalues = np.asarray(values, dtype=float)
        except (TypeError, ValueError):
            valid_values = np.asarray(values[valid_mask], dtype=object)
            if valid_values.size or state_labels is not None:
                categories, valid_codes = category_codes(valid_values)
            else:
                categories = np.array([], dtype=object)
                valid_codes = np.array([], dtype=int)
            cvalues = np.zeros(values.size, dtype=int)
            cvalues[valid_mask] = valid_codes

            try:
                if isinstance(cmap_orig, str) and len(categories):
                    cmap = toyplot.color.brewer.map(
                        cmap_orig,
                        count=len(categories),
                        domain_min=domain_min,
                        domain_max=domain_max,
                        reverse=reverse,
                    )
            except KeyError:
                cmap = toyplot.color.brewer.map(
                    cmap_orig,
                    count=max(3, len(categories)),
                    domain_min=domain_min,
                    domain_max=domain_max,
                    reverse=reverse,
                )

        if state_labels is not None:
            if cmap.domain.min is None:
                cmap.domain.min = 0
            if cmap.domain.max is None:
                cmap.domain.max = max(1, len(state_labels) - 1)
        valid_cvalues = np.asarray(cvalues[valid_mask])
        if valid_cvalues.size:
            if cmap.domain.min is None:
                cmap.domain.min = np.nanmin(valid_cvalues)
            if cmap.domain.max is None:
                cmap.domain.max = np.nanmax(valid_cvalues)
        colors = cmap.colors(cvalues)

    if nan_value is None:
        colors[missing_mask] = ToyColor((0, 0, 0, 0))
    else:
        colors[missing_mask] = cmap.color(nan_value)
    if metadata is not None:
        category_colors = None
        if categories is not None:
            category_colors = (
                np.asarray([cmap.color(i) for i in range(len(categories))])
                if isinstance(cmap, toyplot.color.Palette)
                else cmap.colors(np.arange(len(categories)))
            )
        metadata.update(
            category_colors=category_colors,
            colormap=deepcopy(cmap),
            categorical=categories is not None,
            categories=None if categories is None else categories.copy(),
            values=values.copy(),
            colors=colors.copy(),
            missing=missing_mask.copy(),
        )
    return colors


def _coerce_values_data(data: pd.Series | Sequence[Any]) -> np.ndarray:
    """Return object array from Series or Sequence input."""
    if isinstance(data, pd.Series):
        if data.empty:
            return np.array([], dtype=float)

        idx = np.asarray(data.index)
        if np.issubdtype(idx.dtype, np.integer):
            idx = idx.astype(int, copy=False)
        else:
            try:
                idxf = pd.to_numeric(data.index, errors="raise").to_numpy(dtype=float)
            except Exception as exc:
                raise ToytreeError(
                    "Series index must contain integer node idx labels."
                ) from exc
            if np.any(~np.isfinite(idxf)) or np.any(idxf != np.floor(idxf)):
                raise ToytreeError("Series index must contain integer node idx labels.")
            idx = idxf.astype(int)
        if np.any(idx < 0):
            raise ToytreeError("Series index cannot contain negative idx labels.")
        if np.unique(idx).size != idx.size:
            raise ToytreeError("Series index contains duplicate idx labels.")

        values = np.full(int(idx.max()) + 1, np.nan, dtype=object)
        values[idx] = data.to_numpy(dtype=object)
        return values

    values = np.asarray(data, dtype=object)
    if values.ndim != 1:
        raise ToytreeError("data must be one-dimensional.")
    return values


def _load_toyplot():
    """Import toyplot only when a color-mapping helper is actually called."""
    import toyplot

    return toyplot


def _load_toycolor():
    """Import ToyColor only when a color-mapping helper is actually called."""
    from toytree.color import ToyColor

    return ToyColor
