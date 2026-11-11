"""Shared tip-slot bounds in data or projected coordinates."""

import numpy as np


def _shown_tip_indices(show: np.ndarray) -> np.ndarray:
    """Return visible tip indices once for domain / extent filtering."""
    return np.flatnonzero(np.asarray(show, dtype=bool)).astype(int)


def _midpoint_bounds(values: np.ndarray) -> np.ndarray:
    """Return slot boundaries that match the rectangular render helpers."""
    nvals = int(values.size)
    if nvals == 1:
        return np.array([values[0] - 0.5, values[0] + 0.5], dtype=float)

    bounds = np.zeros(nvals + 1, dtype=float)
    bounds[1:-1] = 0.5 * (values[:-1] + values[1:])
    bounds[0] = values[0] - 0.5 * (values[1] - values[0])
    bounds[-1] = values[-1] + 0.5 * (values[-1] - values[-2])
    return bounds


def _narrow_slot_bounds(
    slot_min: np.ndarray,
    slot_max: np.ndarray,
    fill_width: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return centered occupied bounds inside each rectangular tip slot."""
    center = 0.5 * (slot_min + slot_max)
    half = 0.5 * float(fill_width) * (slot_max - slot_min)
    return center - half, center + half


def _get_rectangular_tip_slot_occupied_bounds(
    centers: np.ndarray,
    fill_width: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return occupied slot corners in raw coordinates for rectangular tips."""
    order = np.argsort(centers)
    sorted_centers = np.asarray(centers[order], dtype=float)
    bounds = _midpoint_bounds(sorted_centers)
    lower_sorted, upper_sorted = _narrow_slot_bounds(
        bounds[:-1],
        bounds[1:],
        fill_width,
    )
    lower = np.zeros(sorted_centers.size, dtype=float)
    upper = np.zeros(sorted_centers.size, dtype=float)
    lower[order] = lower_sorted
    upper[order] = upper_sorted
    return lower, upper


def _get_rectangular_tip_rect_domain(
    ntable: np.ndarray,
    layout: str,
    show: np.ndarray,
    fill_width: float,
    axis: str,
) -> tuple[float, float] | None:
    """Return occupied rectangular corners for the orthogonal raw domain."""
    shown = _shown_tip_indices(show)
    if shown.size == 0:
        return None

    # Rectangular bars / tiles consume one axis for depth and the orthogonal
    # axis for their occupied slot width. Only the orthogonal axis needs the
    # widened raw-domain corners; depth remains a pixel-space extent.
    if layout in ("u", "d") and axis == "x":
        lower, upper = _get_rectangular_tip_slot_occupied_bounds(
            ntable[:, 0],
            fill_width,
        )
    elif layout in ("r", "l") and axis == "y":
        lower, upper = _get_rectangular_tip_slot_occupied_bounds(
            ntable[:, 1],
            fill_width,
        )
    else:
        return None

    return float(np.min(lower[shown])), float(np.max(upper[shown]))
