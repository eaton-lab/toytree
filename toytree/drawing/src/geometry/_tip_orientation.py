"""Shared readable orientation for radial tip text."""

import numpy as np


def radial_tip_orientation(angles):
    """Return readable angles and a left-facing mask without mutating input.

    Exactly vertical labels retain their direction: +90 above, -90 below.
    Left-facing labels use an end anchor and a reversed anchor shift.
    """
    normalized = np.asarray(angles, dtype=float) % 360.0
    flip = (normalized > 90.0) & (normalized < 270.0)
    readable = np.where(flip, normalized - 180.0, normalized)
    readable = np.where(readable > 180.0, readable - 360.0, readable)
    return readable, flip
