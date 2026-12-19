#!/usr/bin/env python

"""Map feature values to colors for plotting."""

from __future__ import annotations

from collections.abc import Mapping, Set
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
        A ToyTree from which to read raw values and scientific metadata.
    feature: str
        Name of a feature to extract from tree nodes.
    cmap: str or toyplot.color.Map
        A named map, Toyplot Map or Palette, or ordered sequence of colors.
        Reusable objects are copied; mapping never changes their domain or colors.
    domain_min: float or None
        Finite lower bound. Precedence is this argument, the map's configured
        endpoint, then the observed minimum. Explicit/configured bounds must
        increase strictly. Numeric bounds are invalid for categorical mapping.
    domain_max: float or None
        Finite upper bound, resolved with the same precedence as domain_min.
        Values outside a fixed domain receive the endpoint colors.
    nan_value: float or None
        None gives transparent missing colors. Otherwise supply a finite numeric
        coordinate for continuous mapping, or an in-range integer category
        index for categorical mapping. Replacements never expand the domain.
    tips_only: bool
        Python/NumPy Boolean: restrict extraction and mapping to tip Nodes.
    reverse: bool
        Python/NumPy Boolean: reverse the color curve without changing its domain.

    Returns
    -------
    np.ndarray
        Colors in node-index order with the standard structured RGBA dtype.

    Raises
    ------
    ToytreeError
        If the feature, observations, metadata, or mapping controls are invalid.

    Notes
    -----
    Strings are categorical, including numeric-looking strings. Numeric values
    are quantitative with continuous maps and categorical with palettes. Declared
    state order takes precedence, including unused states. Probability-valued
    features require scalar extraction/summary or pie markers. Missing attributes,
    None, NaN, and pandas missing sentinels share the missing-color policy.
    Automatic constant data maps to the midpoint. Masks do not change domains.
    See get_color_mapped_values for the input and category contracts.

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
    values = _get_color_feature(tree, feature, tips_only)
    return _map_color_values(values, cmap, domain_min, domain_max, nan_value, reverse)


def _get_color_feature(tree, feature, tips_only=False):
    """Extract raw values with metadata, without pandas numeric inference."""
    if not isinstance(tree, ToyTree):
        raise ToytreeError("Feature color mapping requires a ToyTree.")
    if not isinstance(tips_only, (bool, np.bool_)):
        raise ToytreeError("tips_only must be a Boolean.")
    if not isinstance(feature, str) or not feature:
        raise ToytreeError(
            "feature must be a nonempty str name; "
            "use get_color_mapped_values for direct values."
        )
    metadata = tree.feature_metadata
    if feature not in tree.features and feature not in metadata:
        raise ToytreeError(f"Feature {feature!r} not in tree.features.")
    nodes = tree[: tree.ntips] if tips_only else tree
    values = pd.Series([getattr(n, feature, None) for n in nodes], dtype=object)
    values.attrs["metadata"] = metadata.get(feature, {})
    return values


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
        A named map, Toyplot Map or Palette, or ordered sequence of colors.
        Reusable objects are copied; mapping never changes their domain or colors.
    domain_min: float or None
        Finite lower bound. Precedence is this argument, the map's configured
        endpoint, then the observed minimum. Explicit/configured bounds must
        increase strictly. Numeric bounds are invalid for categorical mapping.
    domain_max: float or None
        Finite upper bound, resolved with the same precedence as domain_min.
        Values outside a fixed domain receive the endpoint colors.
    nan_value: float or None
        None gives transparent missing colors. Otherwise supply a finite numeric
        coordinate for continuous mapping, or an in-range integer category
        index for categorical mapping. Replacements never expand the domain.
    reverse: bool
        Python/NumPy Boolean: reverse the color curve without changing its domain.

    Returns
    -------
    np.ndarray
        Colors mapped to the entered values. Empty input returns an empty array.

    Raises
    ------
    ToytreeError
        If `data` is a plain str or Mapping, if Series index labels are not
        unique nonnegative Python/NumPy integers, or if colormap input is invalid.

    Notes
    -----
    Inputs must be one-dimensional real numbers or strings; mixed string/numeric
    observations, Booleans, complex values, infinities, and nested containers are
    rejected. Nullable numeric Series remain quantitative. Series gaps, None, NaN,
    and pandas missing sentinels are missing; indices are never coerced.

    Metadata and pandas categorical order include unused states. Without declared
    states, strings sort lexically and numeric categories numerically, preserving
    identities. Palettes need a color for every category; missing values consume
    no slot. Continuous maps sampled for categories span the curve, with one
    category at its midpoint. Probability metadata is rejected: extract a scalar
    probability/summary into a plain sequence, or use pie markers.

    Automatic numeric constants use the gradient midpoint. All-missing inputs
    remain transparent unless a replacement is requested, which requires domain
    or category information. Empty input validates arguments and returns an empty
    RGBA array. Source values, metadata, and reusable maps are never modified.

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


def _prepare_color_values(data):
    """Validate metadata, observations, and sparse placement before allocating."""
    from toytree.data._src.map_values import _numeric_value
    from toytree.data._src.metadata import metadata_from_data, validate_feature_values

    if isinstance(data, (str, bytes, Mapping, Set)):
        raise ToytreeError("Color data must be a one-dimensional sequence or Series.")
    # Scientific state metadata allows string/integer labels. Pandas categories
    # also allow real-valued identities; validate those as color observations
    # without broadening the scientific metadata vocabulary.
    if isinstance(getattr(data, "dtype", None), pd.CategoricalDtype):
        source = metadata_from_data(data.astype(object))
        if source is None:
            states, _, _, _, _ = _prepare_color_values(list(data.cat.categories))
            source = {"type": "categorical", "state_labels": states}
    else:
        source = metadata_from_data(data)
    source = source or {}
    if source.get("type") == "probabilities":
        raise ToytreeError(
            "Cannot color-map probability vectors; extract a scalar probability "
            "or summary, or use pie markers."
        )
    positions = None
    if isinstance(data, pd.Series):
        indices = list(data.index)
        if any(
            isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer))
            for i in indices
        ):
            raise ToytreeError("Series index must contain integer node idx labels.")
        indices = [int(i) for i in indices]
        if any(i < 0 for i in indices) or len(set(indices)) != len(indices):
            raise ToytreeError("Series indices must be unique and nonnegative.")
        length = max(indices) + 1 if indices else 0
        # RGBA output alone needs four doubles at every dense index.
        if length > np.iinfo(np.intp).max // 32:
            raise ToytreeError("Series index exceeds dense array index capacity.")
        positions = np.asarray(indices, dtype=np.intp)
    try:
        raw = np.asarray(data, dtype=object)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("Color data must be one-dimensional.") from exc
    if raw.ndim != 1:
        raise ToytreeError("Color data must be one-dimensional.")
    values = []
    for value in raw:
        if isinstance(value, str):
            values.append(value)
        else:
            try:
                values.append(_numeric_value(value))
            except ToytreeError as exc:
                raise ToytreeError(
                    "Color values must be real numbers or strings, not Booleans, "
                    "complex values, infinities, or containers."
                ) from exc
    observed = [v for v in values if v is not None]
    if any(isinstance(v, str) for v in observed) and not all(
        isinstance(v, str) for v in observed
    ):
        raise ToytreeError("Color data cannot mix strings and numeric observations.")
    validate_feature_values(values, source)
    if positions is None:
        positions, length = np.arange(len(values), dtype=np.intp), len(values)
    return values, observed, positions, length, source


def _resolve_map(cmap):
    """Resolve a named map or copy a caller-owned map/palette."""
    toyplot = _load_toyplot()
    cmap = "Spectral" if cmap is None else cmap
    if isinstance(cmap, str):
        for library in (
            toyplot.color.brewer,
            toyplot.color.linear,
            toyplot.color.diverging,
        ):
            try:
                return library.map(cmap)
            except KeyError:
                pass
        raise ToytreeError("Invalid colormap. " + CMAP_ERROR)
    if isinstance(cmap, (toyplot.color.Map, toyplot.color.Palette)):
        return deepcopy(cmap)
    if isinstance(cmap, (Mapping, Set)):
        raise ToytreeError(
            "Colormap must be a map name, Map, Palette, or ordered color sequence."
        )
    try:
        return toyplot.color.Palette(cmap)
    except Exception as exc:
        raise ToytreeError("Invalid colormap. " + CMAP_ERROR) from exc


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
    """Map once and optionally retain an independent snapshot for keys."""
    from toytree.data._src._color_map import StableColorMap, color_number, validate_rgba
    from toytree.data._src.map_values import _fraction

    if not isinstance(reverse, (bool, np.bool_)):
        raise ToytreeError("reverse must be a Boolean.")
    low = None if domain_min is None else color_number(domain_min, "domain_min")
    high = None if domain_max is None else color_number(domain_max, "domain_max")
    replacement = None if nan_value is None else color_number(nan_value, "nan_value")
    values, observed, positions, length, source = _prepare_color_values(data)
    resolved = _resolve_map(cmap)
    toyplot = _load_toyplot()
    palette = (
        resolved
        if isinstance(resolved, toyplot.color.Palette)
        else getattr(resolved, "_palette", None)
    )
    if palette is not None:
        if not len(palette):
            raise ToytreeError("Colormap palette cannot be empty.")
        validate_rgba(np.array([palette.color(i) for i in range(len(palette))]))
    if isinstance(resolved, toyplot.color.Map) and not callable(
        getattr(resolved, "colors", None)
    ):
        raise ToytreeError("Colormap must provide a colors() method.")
    if hasattr(resolved, "_stops"):
        stops = np.asarray(resolved._stops)
        if not np.isfinite(stops).all() or (np.diff(stops) <= 0).any():
            raise ToytreeError("Colormap stops must be finite and strictly increasing.")
    discrete = isinstance(
        resolved, (toyplot.color.CategoricalMap, toyplot.color.Palette)
    )
    states = source.get("state_labels")
    categorical = bool(
        discrete or states is not None or (observed and isinstance(observed[0], str))
    )
    categories, category_colors = None, None
    if categorical:
        if low is not None or high is not None:
            raise ToytreeError(
                "Numeric domain bounds are not valid for categorical mappings."
            )
        # Exact numeric keys prevent NumPy comparisons from rounding large integers.
        identity = (
            (lambda v: v) if observed and isinstance(observed[0], str) else _fraction
        )
        if states is not None:
            categories = list(states)
            identity = (
                (lambda v: v) if states and isinstance(states[0], str) else _fraction
            )
        else:
            unique = {identity(v): v for v in observed}
            categories = [unique[k] for k in sorted(unique)]
        if discrete:
            if isinstance(cmap, str) and categories:
                try:
                    resolved = toyplot.color.brewer.map(
                        cmap, count=max(3, len(categories))
                    )
                except KeyError as exc:
                    raise ToytreeError(CATEGORICAL_TOO_FEW_CATEGORIES) from exc
            palette = (
                resolved
                if isinstance(resolved, toyplot.color.Palette)
                else resolved._palette
            )
            if not len(palette) or len(categories) > len(palette):
                raise ToytreeError(PALETTE_TOO_FEW_CATEGORIES)
            palette_colors = np.array([palette.color(i) for i in range(len(palette))])
            if reverse:
                palette_colors = palette_colors[::-1]
            validate_rgba(palette_colors)
            category_colors = palette_colors[: len(categories)].copy()
            resolved = (
                toyplot.color.Palette(palette_colors)
                if isinstance(resolved, toyplot.color.Palette)
                else toyplot.color.CategoricalMap(toyplot.color.Palette(palette_colors))
            )
        else:
            # Categories occupy the whole color curve, independent of measurement units.
            curve = deepcopy(resolved)
            configured_low = curve.domain.min
            configured_high = curve.domain.max
            if configured_low is not None:
                configured_low = color_number(configured_low, "domain_min")
            if configured_high is not None:
                configured_high = color_number(configured_high, "domain_max")
            if (
                configured_low is not None
                and configured_high is not None
                and _fraction(configured_low) >= _fraction(configured_high)
            ):
                raise ToytreeError("Continuous map domain must be increasing.")
            if getattr(curve, "_center", None) is not None:
                from toytree.data._src._color_map import normalize

                if configured_low is None or configured_high is None:
                    raise ToytreeError(
                        "A centered map needs a configured domain "
                        "when sampled for categories."
                    )
                center = color_number(curve._center, "colormap center")
                if (
                    not _fraction(configured_low)
                    < _fraction(center)
                    < _fraction(configured_high)
                ):
                    raise ToytreeError("Colormap center must lie inside its domain.")
                curve._center = normalize([center], configured_low, configured_high)[0]
            resolved = StableColorMap(curve, 0.0, 1.0, reverse)
            coordinates = (
                np.linspace(0.0, 1.0, len(categories))
                if len(categories) > 1
                else [0.5] * len(categories)
            )
            category_colors = resolved.colors(coordinates)
        validate_rgba(category_colors)
        lookup = {identity(v): i for i, v in enumerate(categories)}
        if replacement is not None:
            if not isinstance(
                replacement, (int, np.integer)
            ) or not 0 <= replacement < len(categories):
                raise ToytreeError(
                    "Categorical nan_value must be an in-range integer category index."
                )
        observed_colors = category_colors[[lookup[identity(v)] for v in observed]]
        missing_color = (
            (0.0, 0.0, 0.0, 0.0)
            if replacement is None
            else category_colors[replacement]
        )
    else:
        low = low if low is not None else resolved.domain.min
        high = high if high is not None else resolved.domain.max
        configured = low is not None or high is not None
        low = None if low is None else color_number(low, "domain_min")
        high = None if high is None else color_number(high, "domain_max")
        if observed:
            low = min(observed, key=_fraction) if low is None else low
            high = max(observed, key=_fraction) if high is None else high
        if (
            low is not None
            and high is not None
            and (
                _fraction(low) > _fraction(high)
                or (configured and _fraction(low) == _fraction(high))
            )
        ):
            raise ToytreeError(
                "Continuous domain must be increasing; "
                "use reverse=True to reverse colors."
            )
        resolved = StableColorMap(resolved, low, high, reverse)
        observed_colors = resolved.colors(observed)
        missing_color = (
            (0.0, 0.0, 0.0, 0.0)
            if replacement is None or not length
            else resolved.color(replacement)
        )
    try:
        colors = np.empty(length, dtype=toyplot.color.dtype)
        colors[:] = missing_color
        dense_values = np.full(length, None, dtype=object)
        dense_values[positions] = values
    except (MemoryError, ValueError) as exc:
        raise ToytreeError(
            "Cannot allocate the dense node-indexed color result."
        ) from exc
    mask = np.array([v is not None for v in values])
    colors[positions[mask.astype(bool)]] = observed_colors
    validate_rgba(colors)
    if metadata is not None:
        metadata.update(
            category_colors=deepcopy(category_colors),
            colormap=deepcopy(resolved),
            categorical=bool(categorical),
            categories=None
            if categories is None
            else np.asarray(categories, dtype=object),
            values=dense_values,
            colors=colors.copy(),
            missing=np.array([v is None for v in dense_values], dtype=bool),
        )
    return colors


def _load_toyplot():
    """Import plotting dependencies only when colors are requested."""
    import toyplot

    return toyplot
