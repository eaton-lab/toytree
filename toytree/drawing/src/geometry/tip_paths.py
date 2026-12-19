"""Projected path construction for rectangular and circular tip tracks."""

import numpy as np

from .tip_slots import _midpoint_bounds, _narrow_slot_bounds


def _build_rectangular_tip_paths_px(
    start_x_px: np.ndarray,
    start_y_px: np.ndarray,
    end_x_px: np.ndarray,
    end_y_px: np.ndarray,
    layout: str,
    bezier_fractions: tuple[float, float],
) -> list[str]:
    """Build SVG path strings for rectangular tip-path annotations."""
    paths = []
    frac0 = float(bezier_fractions[0])
    frac1 = float(bezier_fractions[1])
    use_line = bool(np.isclose(frac0, 0.0) and np.isclose(frac1, 1.0))

    for idx in range(int(start_x_px.size)):
        start_x = float(start_x_px[idx])
        start_y = float(start_y_px[idx])
        end_x = float(end_x_px[idx])
        end_y = float(end_y_px[idx])

        if layout == "r":
            ctrl1_x = float(start_x + (end_x - start_x) * frac0)
            ctrl1_y = start_y
            ctrl2_x = float(start_x + (end_x - start_x) * frac1)
            ctrl2_y = end_y
        elif layout == "l":
            ctrl1_x = float(start_x + (end_x - start_x) * frac0)
            ctrl1_y = start_y
            ctrl2_x = float(start_x + (end_x - start_x) * frac1)
            ctrl2_y = end_y
        elif layout == "u":
            ctrl1_x = start_x
            ctrl1_y = float(start_y + (end_y - start_y) * frac0)
            ctrl2_x = end_x
            ctrl2_y = float(start_y + (end_y - start_y) * frac1)
        elif layout == "d":
            ctrl1_x = start_x
            ctrl1_y = float(start_y + (end_y - start_y) * frac0)
            ctrl2_x = end_x
            ctrl2_y = float(start_y + (end_y - start_y) * frac1)
        else:
            raise ValueError(f"Unsupported tip-path layout: {layout!r}")

        # Control points share the start and end tangents so rectangular tip
        # paths ease out from one span level and ease back into the other.
        if use_line:
            path = f"M {start_x:.8g} {start_y:.8g} " f"L {end_x:.8g} {end_y:.8g}"
        else:
            path = (
                f"M {start_x:.8g} {start_y:.8g} "
                f"C {ctrl1_x:.8g} {ctrl1_y:.8g} "
                f"{ctrl2_x:.8g} {ctrl2_y:.8g} "
                f"{end_x:.8g} {end_y:.8g}"
            )
        paths.append(path)
    return paths


def _build_rectangular_tile_paths_px(
    tips_x_px: np.ndarray,
    tips_y_px: np.ndarray,
    layout: str,
    offset: float,
    depth: float,
) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Build gapless rectangular tile path strings in pixel coordinates."""
    ntips = int(tips_x_px.size)
    if layout in ("r", "l"):
        span = tips_y_px
        sort_idx = np.argsort(span)
        bounds = _midpoint_bounds(span[sort_idx])
        sign = 1.0 if layout == "r" else -1.0

        paths = [""] * ntips
        slot_min = np.zeros(ntips, dtype=float)
        slot_max = np.zeros(ntips, dtype=float)
        for jdx, tidx in enumerate(sort_idx):
            y0 = float(bounds[jdx])
            y1 = float(bounds[jdx + 1])
            slot_min[tidx] = y0
            slot_max[tidx] = y1
            x0 = float(tips_x_px[tidx] + sign * offset)
            x1 = float(x0 + sign * depth)
            paths[tidx] = (
                f"M {x0:.8g} {y0:.8g} "
                f"L {x1:.8g} {y0:.8g} "
                f"L {x1:.8g} {y1:.8g} "
                f"L {x0:.8g} {y1:.8g} Z"
            )
        return paths, slot_min, slot_max

    span = tips_x_px
    sort_idx = np.argsort(span)
    bounds = _midpoint_bounds(span[sort_idx])
    # Pixel-space y increases downward.
    sign = -1.0 if layout == "u" else 1.0

    paths = [""] * ntips
    slot_min = np.zeros(ntips, dtype=float)
    slot_max = np.zeros(ntips, dtype=float)
    for jdx, tidx in enumerate(sort_idx):
        x0 = float(bounds[jdx])
        x1 = float(bounds[jdx + 1])
        slot_min[tidx] = x0
        slot_max[tidx] = x1
        y0 = float(tips_y_px[tidx] + sign * offset)
        y1 = float(y0 + sign * depth)
        paths[tidx] = (
            f"M {x0:.8g} {y0:.8g} "
            f"L {x1:.8g} {y0:.8g} "
            f"L {x1:.8g} {y1:.8g} "
            f"L {x0:.8g} {y1:.8g} Z"
        )
    return paths, slot_min, slot_max


def _build_circular_tile_paths_px(
    tips_x_px: np.ndarray,
    tips_y_px: np.ndarray,
    root_x_px: float,
    root_y_px: float,
    wrap: bool,
    offset: float,
    depth: float,
) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Build annular-sector tile paths (as polyline approximations) in px."""
    dx = tips_x_px - float(root_x_px)
    dy = tips_y_px - float(root_y_px)
    radii = np.hypot(dx, dy)
    if np.any(radii <= 0.0):
        raise ValueError("tip radii must be positive in circular layout")

    # Use projected coordinates as the geometry source of truth.
    # This avoids mirrored sectors on circular layouts caused by mixing
    # data-space text angles with pixel-space rendering coordinates.
    theta = np.arctan2(dy, dx)

    if wrap:
        # Full-circle layouts are periodic, so use modulo angles.
        theta = np.mod(theta, 2.0 * np.pi)
        order = np.argsort(theta)
        ts = theta[order]
        left, right = _midpoint_bounds_periodic(ts)
    else:
        # Partial fan layouts are open intervals with a missing arc.
        # Determine the seam from geometry: cut at the largest circular gap.
        theta_mod = np.mod(theta, 2.0 * np.pi)
        order0 = np.argsort(theta_mod)
        ts0 = theta_mod[order0]
        gaps = np.diff(np.concatenate([ts0, [ts0[0] + 2.0 * np.pi]]))
        cut = int(np.argmax(gaps))
        start = (cut + 1) % ts0.size
        order = np.roll(order0, -start)
        ts = np.unwrap(theta_mod[order])
        bounds = _midpoint_bounds(ts)
        left = bounds[:-1]
        right = bounds[1:]

    ntips = int(ts.size)

    paths = [""] * ntips
    slot_min = np.zeros(ntips, dtype=float)
    slot_max = np.zeros(ntips, dtype=float)
    for rank, tidx in enumerate(order):
        r_inner = float(radii[tidx] + offset)
        r_outer = float(r_inner + depth)
        if r_inner <= 0.0 or r_outer <= 0.0:
            raise ValueError(
                "offset/depth produce non-positive tile radius in circular layout"
            )

        t0 = float(left[rank])
        t1 = float(right[rank])
        slot_min[tidx] = t0
        slot_max[tidx] = t1
        if wrap and (t1 <= t0):
            t1 += 2.0 * np.pi

        nsteps = max(8, int(np.ceil((t1 - t0) / (np.pi / 18.0))))
        ang = np.linspace(t0, t1, nsteps)
        x_outer = root_x_px + r_outer * np.cos(ang)
        y_outer = root_y_px + r_outer * np.sin(ang)
        x_inner = root_x_px + r_inner * np.cos(ang[::-1])
        y_inner = root_y_px + r_inner * np.sin(ang[::-1])

        parts = [f"M {x_outer[0]:.8g} {y_outer[0]:.8g}"]
        for i in range(1, nsteps):
            parts.append(f"L {x_outer[i]:.8g} {y_outer[i]:.8g}")
        for i in range(nsteps):
            parts.append(f"L {x_inner[i]:.8g} {y_inner[i]:.8g}")
        parts.append("Z")
        paths[tidx] = " ".join(parts)
    return paths, slot_min, slot_max


def _build_rectangular_bar_paths_px(
    tips_x_px: np.ndarray,
    tips_y_px: np.ndarray,
    layout: str,
    offset: float,
    widths: np.ndarray,
    fill_width: float,
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build tip bar paths in rectangular layouts."""
    ntips = int(tips_x_px.size)
    if layout in ("r", "l"):
        span = tips_y_px
        sort_idx = np.argsort(span)
        bounds = _midpoint_bounds(span[sort_idx])
        sign = 1.0 if layout == "r" else -1.0

        paths = [""] * ntips
        slot_min = np.zeros(ntips, dtype=float)
        slot_max = np.zeros(ntips, dtype=float)
        occupied_min = np.zeros(ntips, dtype=float)
        occupied_max = np.zeros(ntips, dtype=float)
        for jdx, tidx in enumerate(sort_idx):
            y0 = float(bounds[jdx])
            y1 = float(bounds[jdx + 1])
            slot_min[tidx] = y0
            slot_max[tidx] = y1
            oy0, oy1 = _narrow_slot_bounds(y0, y1, fill_width)
            occupied_min[tidx] = oy0
            occupied_max[tidx] = oy1
            x0 = float(tips_x_px[tidx] + sign * offset)
            x1 = float(x0 + sign * widths[tidx])
            paths[tidx] = (
                f"M {x0:.8g} {oy0:.8g} "
                f"L {x1:.8g} {oy0:.8g} "
                f"L {x1:.8g} {oy1:.8g} "
                f"L {x0:.8g} {oy1:.8g} Z"
            )
        return paths, slot_min, slot_max, occupied_min, occupied_max

    span = tips_x_px
    sort_idx = np.argsort(span)
    bounds = _midpoint_bounds(span[sort_idx])
    sign = -1.0 if layout == "u" else 1.0

    paths = [""] * ntips
    slot_min = np.zeros(ntips, dtype=float)
    slot_max = np.zeros(ntips, dtype=float)
    occupied_min = np.zeros(ntips, dtype=float)
    occupied_max = np.zeros(ntips, dtype=float)
    for jdx, tidx in enumerate(sort_idx):
        x0 = float(bounds[jdx])
        x1 = float(bounds[jdx + 1])
        slot_min[tidx] = x0
        slot_max[tidx] = x1
        ox0, ox1 = _narrow_slot_bounds(x0, x1, fill_width)
        occupied_min[tidx] = ox0
        occupied_max[tidx] = ox1
        y0 = float(tips_y_px[tidx] + sign * offset)
        y1 = float(y0 + sign * widths[tidx])
        paths[tidx] = (
            f"M {ox0:.8g} {y0:.8g} "
            f"L {ox1:.8g} {y0:.8g} "
            f"L {ox1:.8g} {y1:.8g} "
            f"L {ox0:.8g} {y1:.8g} Z"
        )
    return paths, slot_min, slot_max, occupied_min, occupied_max


def _build_circular_bar_paths_px(
    tips_x_px: np.ndarray,
    tips_y_px: np.ndarray,
    root_x_px: float,
    root_y_px: float,
    wrap: bool,
    offset: float,
    depths: np.ndarray,
    fill_width: float,
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build tip bar paths in circular layouts."""
    dx = tips_x_px - float(root_x_px)
    dy = tips_y_px - float(root_y_px)
    radii = np.hypot(dx, dy)
    if np.any(radii <= 0.0):
        raise ValueError("tip radii must be positive in circular layout")

    theta = np.arctan2(dy, dx)

    if wrap:
        theta = np.mod(theta, 2.0 * np.pi)
        order = np.argsort(theta)
        ts = theta[order]
        left, right = _midpoint_bounds_periodic(ts)
    else:
        theta_mod = np.mod(theta, 2.0 * np.pi)
        order0 = np.argsort(theta_mod)
        ts0 = theta_mod[order0]
        gaps = np.diff(np.concatenate([ts0, [ts0[0] + 2.0 * np.pi]]))
        cut = int(np.argmax(gaps))
        start = (cut + 1) % ts0.size
        order = np.roll(order0, -start)
        ts = np.unwrap(theta_mod[order])
        bounds = _midpoint_bounds(ts)
        left = bounds[:-1]
        right = bounds[1:]

    ntips = int(ts.size)
    paths = [""] * ntips
    slot_min = np.zeros(ntips, dtype=float)
    slot_max = np.zeros(ntips, dtype=float)
    occupied_min = np.zeros(ntips, dtype=float)
    occupied_max = np.zeros(ntips, dtype=float)
    for rank, tidx in enumerate(order):
        t0 = float(left[rank])
        t1 = float(right[rank])
        slot_min[tidx] = t0
        slot_max[tidx] = t1
        o0, o1 = _narrow_slot_bounds(t0, t1, fill_width)
        occupied_min[tidx] = o0
        occupied_max[tidx] = o1

        r_inner = float(radii[tidx] + offset)
        r_outer = float(r_inner + depths[tidx])
        if r_inner <= 0.0 or r_outer <= 0.0:
            raise ValueError(
                "offset/depth produce non-positive bar radius in circular layout"
            )

        nsteps = max(8, int(np.ceil((o1 - o0) / (np.pi / 18.0))))
        ang = np.linspace(o0, o1, nsteps)
        x_outer = root_x_px + r_outer * np.cos(ang)
        y_outer = root_y_px + r_outer * np.sin(ang)
        x_inner = root_x_px + r_inner * np.cos(ang[::-1])
        y_inner = root_y_px + r_inner * np.sin(ang[::-1])

        parts = [f"M {x_outer[0]:.8g} {y_outer[0]:.8g}"]
        for idx in range(1, nsteps):
            parts.append(f"L {x_outer[idx]:.8g} {y_outer[idx]:.8g}")
        for idx in range(nsteps):
            parts.append(f"L {x_inner[idx]:.8g} {y_inner[idx]:.8g}")
        parts.append("Z")
        paths[tidx] = " ".join(parts)
    return paths, slot_min, slot_max, occupied_min, occupied_max


def _midpoint_bounds_periodic(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return periodic midpoint bounds for sorted circular values."""
    nvals = int(values.size)
    left = np.zeros(nvals, dtype=float)
    right = np.zeros(nvals, dtype=float)
    for idx in range(nvals):
        prev_idx = (idx - 1) % nvals
        next_idx = (idx + 1) % nvals
        dprev = (values[idx] - values[prev_idx]) % (2.0 * np.pi)
        dnext = (values[next_idx] - values[idx]) % (2.0 * np.pi)
        left[idx] = values[idx] - 0.5 * dprev
        right[idx] = values[idx] + 0.5 * dnext
    return left, right
