"""Stable, copied continuous maps; imported only when colors are requested."""

from copy import deepcopy

import numpy as np
import toyplot.color

from toytree.data._src.map_values import _fraction, _map_observed, _numeric_value
from toytree.utils import ToytreeError


def color_number(value, name):
    """Validate real coordinates without first rounding integers to floats."""
    try:
        result = _numeric_value(value)
        if result is None:
            raise ValueError
    except (ValueError, ToytreeError) as exc:
        raise ToytreeError(
            f"{name} must be a finite real number, not a Boolean."
        ) from exc
    return result


def normalize(values, low, high):
    """Clip and normalize with exact fallback for exceptional numeric inputs."""
    if _fraction(low) == _fraction(high):
        return np.full(len(values), 0.5)
    # Comparing a NumPy float to a large integer can itself round the integer.
    exceptional = any(
        isinstance(v, (int, np.integer)) and abs(v) > 2**53
        for v in [low, high, *values]
    )
    if exceptional:
        lower, upper = _fraction(low), _fraction(high)
        return np.array(
            [
                float((min(upper, max(lower, _fraction(v))) - lower) / (upper - lower))
                for v in values
            ]
        )
    clipped = [min(high, max(low, v)) for v in values]
    return _map_observed([low, *clipped, high], 0.0, 1.0)[1:-1]


def sample_domain(low, high, count):
    """Sample finite representable coordinates without overflowing the span."""
    low = color_number(low, "domain_min")
    high = color_number(high, "domain_max")
    try:
        lo, hi = float(low), float(high)
    except (ValueError, OverflowError) as exc:
        raise ToytreeError(
            "Color scale domain cannot be represented; rescale the feature."
        ) from exc
    if not np.isfinite([lo, hi]).all() or lo >= hi:
        raise ToytreeError(
            "Color scale domain cannot be represented; "
            "supply an explicit meaningful domain with increasing bounds."
        )
    # Reject collapsed/distorted integer endpoints rather than silently shifting units.
    if _fraction(lo) != _fraction(low) or _fraction(hi) != _fraction(high):
        raise ToytreeError("Color scale domain loses precision; rescale the feature.")
    return _map_observed(np.linspace(0.0, 1.0, count).tolist(), lo, hi)


def validate_rgba(colors):
    """Require standard, finite RGBA output from maps and palettes."""
    try:
        channels = np.array([colors[k] for k in "rgba"])
    except (IndexError, TypeError, ValueError) as exc:
        raise ToytreeError("Colormap must return RGBA colors.") from exc
    if not np.isfinite(channels).all() or (channels < 0).any() or (channels > 1).any():
        raise ToytreeError(
            "Colormap RGBA channels must be finite values between zero and one."
        )
    return colors


class StableColorMap(toyplot.color.Map):
    """Retain measurement units while evaluating a copied curve on [0, 1]."""

    def __init__(self, cmap, low, high, reverse=False):
        super().__init__(low, high)
        if isinstance(cmap, StableColorMap):
            self.curve = deepcopy(cmap.curve)
            self.center = cmap.center
            self.reverse = bool(cmap.reverse) ^ bool(reverse)
        else:
            self.curve = deepcopy(cmap)
            self.center = getattr(self.curve, "_center", None)
            self.reverse = bool(reverse)
            if self.center is not None:
                self.curve._center = None
            self.curve.domain.min, self.curve.domain.max = 0.0, 1.0
        if self.center is not None:
            self.center = color_number(self.center, "colormap center")
            if low is None or high is None or not low < self.center < high:
                raise ToytreeError(
                    "Colormap center must lie strictly inside the resolved domain."
                )

    def colors(self, values, domain_min=None, domain_max=None):
        """Map measurements safely, preserving shape and optional bound overrides."""
        array = np.asarray(values, dtype=object)
        values = [color_number(v, "color value") for v in array.ravel()]
        if not values:
            return np.empty(array.shape, dtype=toyplot.color.dtype)
        low = self.domain.min if domain_min is None else domain_min
        high = self.domain.max if domain_max is None else domain_max
        if low is None or high is None:
            raise ToytreeError("No color domain is available; provide explicit bounds.")
        if self.center is None:
            positions = normalize(values, low, high)
        else:
            positions = np.array(
                [
                    0.5 * normalize([v], low, self.center)[0]
                    if v <= self.center
                    else 0.5 + 0.5 * normalize([v], self.center, high)[0]
                    for v in values
                ]
            )
        if self.reverse:
            positions = 1.0 - positions
        return validate_rgba(self.curve.colors(positions)).reshape(array.shape)

    def color(self, value, domain_min=None, domain_max=None):
        """Return one scalar color with the same domain and reversal."""
        return self.colors([value], domain_min, domain_max)[0]

    def sample_colors(self, low, high, count):
        """Sample a scale curve without rounding its intermediate measurements.

        Adjacent floats and subnormal intervals may have too few representable
        values for a smooth ramp. Evaluate exact fractional positions instead.
        """
        lower, upper = _fraction(self.domain.min), _fraction(self.domain.max)
        start, stop = _fraction(low), _fraction(high)
        center = None if self.center is None else _fraction(self.center)
        positions = []
        for fraction in np.linspace(0.0, 1.0, count):
            value = start + (stop - start) * _fraction(fraction)
            if center is None:
                position = (value - lower) / (upper - lower)
            elif value <= center:
                position = (value - lower) / (center - lower) / 2
            else:
                position = 1 - (upper - value) / (upper - center) / 2
            positions.append(float(position))
        positions = np.asarray(positions)
        if self.reverse:
            positions = 1.0 - positions
        return validate_rgba(self.curve.colors(positions))
