#!/usr/bin/env python

"""Map numeric values into plotting ranges."""

from __future__ import annotations

from collections.abc import Mapping, Set
from fractions import Fraction
from typing import Any, Optional, Sequence, TypeVar

import numpy as np
import pandas as pd

from toytree import ToyTree
from toytree.core.apis import add_toytree_method
from toytree.utils import ToytreeError

ToyTreeType = TypeVar("ToyTreeType")
NAN_NOT_ALLOWED = "Missing values are not allowed when nan_value=None."
ONLY_NUMERIC_ALLOWED = (
    "Range mapping requires real numeric values, excluding Booleans, strings, "
    "complex values, and infinities."
)


@add_toytree_method(ToyTree)
def get_range_mapped_feature(
    tree: ToyTreeType,
    feature: str,
    min_value: float = 5,
    max_value: float = 15,
    nan_value: Optional[float] = 0.0,
    tips_only: bool = False,
) -> np.ndarray:
    """Return numeric values mapped from a named tree feature.

    Parameters
    ----------
    tree: ToyTree
        A ToyTree to extract feature data from.
    feature: str
        Name of a feature to extract from one or more Nodes in the tree.
    min_value: float
        Output endpoint for the smallest observed value; must be finite.
    max_value: float
        Output endpoint for the largest observed value; may be below min_value.
    nan_value: float or None
        Finite output replacement for missing observations (default 0).
        None rejects missing values; an empty input still returns an empty array.
    tips_only: bool
        If True then data is only projected and returned for tip Nodes.

    Notes
    -----
    Constant data maps to the output midpoint. Missing attributes, None, NaN,
    and pandas missing sentinels use nan_value. Categorical and probability
    metadata are rejected even if stored values are numeric. Extraction preserves
    integer precision and never changes the tree or its metadata.

    Raises
    ------
    ToytreeError
        If `feature` is not a str name, does not exist on the tree, or
        contains non-numeric values.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(4).set_node_data("x", [0, 1, 2, 3, 4, 5, 6])
    >>> vals = toytree.data.get_range_mapped_feature(
    ...     tree, "x", min_value=1, max_value=5
    ... )
    >>> float(np.nanmin(vals)), float(np.nanmax(vals))
    (1.0, 5.0)
    >>> tip_vals = tree.get_range_mapped_feature("x", tips_only=True)
    >>> len(tip_vals) == tree.ntips
    True
    """
    values = _get_numeric_feature(tree, feature, tips_only)
    return get_range_mapped_values(values, min_value, max_value, nan_value)


def get_range_mapped_values(
    data: pd.Series | Sequence[Any],
    min_value: float = 5,
    max_value: float = 15,
    nan_value: Optional[float] = 0.0,
) -> np.ndarray:
    """Return values mapped to a value range better for plotting.

    For example, we want to use some feature data such as 'dist' values
    to map Node sizes during plotting, but the dist values are in at
    values of 1/1000 or 1000, i.e., too small or too large for plotting.
    We can use this function to map them into a range more appropriate
    for plotting, such as 5-15 px, while maintaining their _relative_
    differences.

    Parameters
    ----------
    data: pd.Series | Sequence[Any]
        Numeric values to map. If a Series, its index is interpreted as node
        idx labels and values are placed into an array of size max(idx)+1.
        If a Sequence, values are interpreted in positional order.
    min_value: float
        Output endpoint for the smallest observed value; must be finite.
    max_value: float
        Output endpoint for the largest observed value; may be below min_value.
    nan_value: float or None
        Finite output replacement for missing observations (default 0).
        None rejects missing values; an empty input still returns an empty array.

    Notes
    -----
    Values must be real numeric scalars, excluding Booleans, strings, complex
    values, and infinities. Constant data maps to the output midpoint. Equal
    endpoints give a constant output; reversed endpoints give an inverse map.
    Missing observations include None, NaN, pandas missing sentinels, and Series
    index gaps. Empty inputs return an empty float array. Series indices must be
    actual unique nonnegative integers; labels are never coerced. Metadata-bearing
    categorical/probability Series must be explicitly transformed to plain numeric
    values first. Results are floating-point plotting coordinates, not lossless
    storage of the source measurements.

    Raises
    ------
    ToytreeError
        If data is plain str or Mapping, if Series index is invalid,
        if values are non-numeric, or when NaN exists and nan_value is None.

    Examples
    --------
    >>> toytree.data.get_range_mapped_values([0, 10, 20], min_value=2, max_value=4)
    array([2., 3., 4.])

    >>> series = pd.Series([0.0, 10.0], index=[0, 3])
    >>> toytree.data.get_range_mapped_values(
    ...     series, min_value=1, max_value=3, nan_value=0
    ... )
    array([1., 0., 0., 3.])

    >>> toytree.data.get_range_mapped_values([1.0, np.nan, 2.0], 1, 2, nan_value=None)
    Traceback (most recent call last):
    ...
    toytree.utils.src.exceptions.ToytreeError: Missing values are not allowed...
    """
    lower = _output_number(min_value, "min_value")
    upper = _output_number(max_value, "max_value")
    replacement = None if nan_value is None else _output_number(nan_value, "nan_value")
    values, positions, length = _prepare_values(data)
    observed = [i for i, value in enumerate(values) if value is not None]
    if len(observed) < length and replacement is None:
        raise ToytreeError(NAN_NOT_ALLOWED)
    mapped = _map_observed([values[i] for i in observed], lower, upper)
    try:
        result = np.full(
            length, 0.0 if replacement is None else replacement, dtype=float
        )
    except (MemoryError, ValueError) as exc:
        raise ToytreeError(
            "Cannot allocate the dense node-indexed mapping result."
        ) from exc
    if observed:
        result[positions[observed]] = mapped
    return result


def _numeric_value(value):
    """Keep integers exact and distinguish missing scalars from invalid data."""
    if value is None or value is pd.NA or value is pd.NaT:
        return None
    if isinstance(value, (bool, np.bool_)):
        raise ToytreeError(ONLY_NUMERIC_ALLOWED)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        if np.isnan(value):
            return None
        if np.isfinite(value):
            return value
    raise ToytreeError(ONLY_NUMERIC_ALLOWED)


def _output_number(value, name):
    """Output controls must be representable as finite plotting coordinates."""
    try:
        number = _numeric_value(value)
        if number is None:
            raise ValueError
        result = float(number)
        if not np.isfinite(result):
            raise ValueError
    except (ToytreeError, ValueError, OverflowError) as exc:
        raise ToytreeError(
            f"{name} must be a finite real number, not a Boolean."
        ) from exc
    return result


def _check_interpretation(metadata):
    if metadata.get("type") in {"categorical", "probabilities"}:
        raise ToytreeError(
            f"Cannot range-map a feature declared {metadata['type']!r}. "
            "Extract or transform numeric values explicitly and pass a plain "
            "sequence to get_range_mapped_values()."
        )


def _get_numeric_feature(tree, feature, tips_only=False):
    """Read raw node values without pandas inference or loss of integer precision."""
    if not isinstance(tips_only, (bool, np.bool_)):
        raise ToytreeError("tips_only must be a Boolean.")
    if not isinstance(feature, str) or not feature:
        raise ToytreeError(
            "get_range_mapped_feature() requires feature as a nonempty str name. "
            "Use get_range_mapped_values(data=...) for direct value mapping."
        )
    metadata = tree.feature_metadata
    if feature not in tree.features and feature not in metadata:
        raise ToytreeError(f"Feature {feature!r} not in tree.features.")
    _check_interpretation(metadata.get(feature, {}))
    nodes = tree[: tree.ntips] if tips_only else tree
    return [_numeric_value(getattr(node, feature, None)) for node in nodes]


def _get_raw_numeric_feature(tree, feature, tips_only=False):
    """Drawing names use original values, with missing observations hidden by zero."""
    values = _get_numeric_feature(tree, feature, tips_only)
    return np.array(
        [
            0.0 if value is None else _output_number(value, f"feature {feature!r}")
            for value in values
        ],
        dtype=float,
    )


def _prepare_values(data):
    """Validate sparse placement and all observations before dense allocation."""
    from toytree.data._src.metadata import metadata_from_data

    if isinstance(data, (str, bytes, Mapping, Set)):
        raise ToytreeError("data must be a one-dimensional numeric sequence or Series.")
    positions = None
    if isinstance(data, pd.Series):
        _check_interpretation(metadata_from_data(data) or {})
        indices = list(data.index)
        if any(
            isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer))
            for i in indices
        ):
            raise ToytreeError("Series index must contain integer node idx labels.")
        indices = [int(i) for i in indices]
        if any(i < 0 for i in indices):
            raise ToytreeError("Series index cannot contain negative idx labels.")
        if len(set(indices)) != len(indices):
            raise ToytreeError("Series index contains duplicate idx labels.")
        length = max(indices) + 1 if indices else 0
        if length > np.iinfo(np.intp).max // np.dtype(float).itemsize:
            raise ToytreeError("Series index exceeds dense array index capacity.")
        positions = np.asarray(indices, dtype=np.intp)
    try:
        raw = np.asarray(data, dtype=object)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("data must be a one-dimensional numeric sequence.") from exc
    if raw.ndim != 1:
        raise ToytreeError("data must be one-dimensional.")
    values = [_numeric_value(value) for value in raw]
    if positions is None:
        positions = np.arange(len(values), dtype=np.intp)
        length = len(values)
    return values, positions, length


def _fraction(value):
    """Represent input numbers exactly for exceptional-range interpolation."""
    if isinstance(value, int):
        return Fraction(value)
    return Fraction(*value.as_integer_ratio())


def _map_exact(values, lower, upper):
    """Fallback avoids overflow, underflow, and premature integer rounding."""
    numbers = [_fraction(value) for value in values]
    low, high = min(numbers), max(numbers)
    start, end = _fraction(lower), _fraction(upper)
    if low == high:
        return np.full(len(values), float((start + end) / 2))
    span = high - low
    return np.array(
        [
            float(((high - value) * start + (value - low) * end) / span)
            for value in numbers
        ]
    )


def _map_observed(values, lower, upper):
    if not values:
        return np.array([], dtype=float)
    if lower == upper:
        return np.full(len(values), lower)
    if any(0 < abs(bound) < np.finfo(float).tiny for bound in (lower, upper)):
        return _map_exact(values, lower, upper)
    # The usual float path is vectorized. Large integers and extended precision
    # stay exact until interpolation rather than collapsing during float casting.
    if any(
        (isinstance(value, int) and abs(value) > 2**53)
        or (isinstance(value, np.floating) and value.dtype.itemsize > 8)
        for value in values
    ):
        return _map_exact(values, lower, upper)
    array = np.asarray(values, dtype=float)
    low, high = array.min(), array.max()
    if low == high:
        return np.full(len(values), float((_fraction(lower) + _fraction(upper)) / 2))
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise", under="ignore"):
            if low < 0 < high:
                scale = max(-low, high)
                fractions = (array / scale - low / scale) / (high / scale - low / scale)
            else:
                fractions = (array - low) / (high - low)
            if (lower >= 0 and upper >= 0) or (lower <= 0 and upper <= 0):
                # Same-sign endpoints have a finite difference. This form is
                # monotone even when endpoints are adjacent representable floats.
                result = lower + fractions * (upper - lower)
            else:
                result = (1 - fractions) * lower + fractions * upper
    except FloatingPointError:
        return _map_exact(values, lower, upper)
    interior = (array > low) & (array < high)
    collapsed = interior & ((fractions == 0) | (fractions == 1))
    # Near cancellation of output terms can erase meaningful source differences.
    # Use exact interpolation for these exceptional cases, including a ratio
    # that underflowed before a large output scale could restore its magnitude.
    scale = max(abs(lower), abs(upper))
    cancellation = (
        interior
        & (lower < 0 < upper or upper < 0 < lower)
        & (np.abs(result) / scale < 1e-8)
    )
    if np.any(collapsed | cancellation):
        return _map_exact(values, lower, upper)
    # Correct harmless rounding at endpoints; never let plotting values escape
    # the requested interval. Missing replacements are applied separately.
    result = np.clip(result, min(lower, upper), max(lower, upper))
    result[array == low] = lower
    result[array == high] = upper
    return result
