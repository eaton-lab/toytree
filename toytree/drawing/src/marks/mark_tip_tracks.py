"""Tip-aligned tiles, bars, paths, and labels with layout-aware extents."""

from typing import Any, Mapping, Sequence, Tuple

import numpy as np
import toyplot
from toyplot.mark import Mark

from toytree.drawing.src.geometry.tip_slots import (
    _get_rectangular_tip_rect_domain,
    _get_rectangular_tip_slot_occupied_bounds,
    _shown_tip_indices,
)


class AnnotationTipTileMark(Mark):
    """Polygon path annotation mark for tip-aligned tile rendering."""

    def __init__(
        self,
        ntable: np.ndarray,
        root_xy: np.ndarray,
        layout: str,
        depth: float,
        offset: float,
        show: np.ndarray,
        colors: np.ndarray | None,
        fill_color: Any,
        opacity: np.ndarray,
        style: Mapping[str, Any],
    ):
        Mark.__init__(self, annotation=True)
        self._coordinate_axes = ["x", "y"]
        self.ntable = ntable
        self.root_xy = root_xy
        self.layout = layout
        self.depth = depth
        self.offset = offset
        self.show = show
        self.colors = colors
        self.fill_color = fill_color
        self.opacity = opacity
        self.style = style
        self.tip_indices = np.array([], dtype=int)
        self.paths: list[str] = []
        self.slot_min = np.array([], dtype=float)
        self.slot_max = np.array([], dtype=float)
        self.slot_kind = ""
        self.label = None
        self.label_angle = 0.0
        self.label_gap = 8.0
        self.label_style = {}

    def label_geometry(self):
        """Return the heading's data anchor, pixel shift and text bounds."""
        shown = _shown_tip_indices(self.show)
        if not self.label or not shown.size:
            return None
        vertical = self.layout in ("r", "l")
        span = self.ntable[:, 1 if vertical else 0]
        lows, highs = _get_rectangular_tip_slot_occupied_bounds(span, 1.0)
        idx = shown[np.argmax(highs[shown]) if vertical else np.argmin(lows[shown])]
        anchor = self.ntable[idx].copy()
        anchor[1 if vertical else 0] = highs[idx] if vertical else lows[idx]
        bounds = np.array(
            [
                float(value[0])
                for value in toyplot.text.extents(
                    [self.label], [self.label_angle], self.label_style
                )
            ]
        )
        left, right, top, bottom = bounds
        center = self.offset + self.depth / 2.0
        pad = _visible_stroke_pad(self.style)
        if vertical:
            shift = np.array(
                [
                    (center if self.layout == "r" else -center) - (left + right) / 2,
                    -self.label_gap - pad - bottom,
                ]
            )
        else:
            shift = np.array(
                [
                    -self.label_gap - pad - right,
                    (center if self.layout == "d" else -center) - (top + bottom) / 2,
                ]
            )
        return anchor, shift, bounds

    def domain(self, axis: str) -> Tuple[float | None, float | None]:
        """Return rectangular occupied corners or circular tip centers."""
        shown = _shown_tip_indices(self.show)
        if shown.size == 0:
            return (None, None)

        rect_domain = _get_rectangular_tip_rect_domain(
            ntable=self.ntable,
            layout=self.layout,
            show=self.show,
            fill_width=1.0,
            axis=axis,
        )
        if rect_domain is not None:
            return rect_domain

        index = self._coordinate_axes.index(axis)
        domain = toyplot.data.minimax(self.ntable[shown, index])
        return float(domain[0]), float(domain[1])

    def extents(
        self,
        axis: str | Sequence[str],
    ) -> Tuple[Tuple[np.ndarray], Tuple[np.ndarray]]:
        """Return layout-aware extents for tile offset / depth in px units."""
        axes = (
            [axis]
            if isinstance(axis, str) and axis in self._coordinate_axes
            else list(axis)
        )
        shown = _shown_tip_indices(self.show)
        x_coords = self.ntable[shown, 0].copy()
        y_coords = self.ntable[shown, 1].copy()

        ntips = shown.size
        a0 = float(self.offset)
        a1 = float(self.offset + self.depth)
        min_d = min(a0, a1)
        max_d = max(a0, a1)
        stroke_pad = _visible_stroke_pad(self.style)

        left = np.zeros(ntips, dtype=float)
        right = np.zeros(ntips, dtype=float)
        top = np.zeros(ntips, dtype=float)
        bottom = np.zeros(ntips, dtype=float)

        if self.layout == "r":
            left[:] = min(0.0, min_d) - stroke_pad
            right[:] = max(0.0, max_d) + stroke_pad
            top[:] = -stroke_pad
            bottom[:] = stroke_pad
        elif self.layout == "l":
            left[:] = -max(0.0, max_d) - stroke_pad
            right[:] = -min(0.0, min_d) + stroke_pad
            top[:] = -stroke_pad
            bottom[:] = stroke_pad
        elif self.layout == "d":
            left[:] = -stroke_pad
            right[:] = stroke_pad
            top[:] = min(0.0, min_d) - stroke_pad
            bottom[:] = max(0.0, max_d) + stroke_pad
        elif self.layout == "u":
            left[:] = -stroke_pad
            right[:] = stroke_pad
            top[:] = -max(0.0, max_d) - stroke_pad
            bottom[:] = -min(0.0, min_d) + stroke_pad
        else:
            # Circular tiles can extend in any direction around each tip.
            # Use symmetric reach so autosizing does not clip outer arcs.
            reach = max(abs(min_d), abs(max_d)) + stroke_pad
            left[:] = -reach
            right[:] = reach
            top[:] = -reach
            bottom[:] = reach

        if self.layout in ("u", "d"):
            occ_min, occ_max = _get_rectangular_tip_slot_occupied_bounds(
                self.ntable[:, 0],
                1.0,
            )
            x_coords = np.concatenate((occ_min[shown], occ_max[shown]))
            y_coords = np.repeat(y_coords, 2)
            left = np.concatenate((np.full(ntips, -stroke_pad), np.zeros(ntips)))
            right = np.concatenate((np.zeros(ntips), np.full(ntips, stroke_pad)))
            top = np.concatenate((top, top))
            bottom = np.concatenate((bottom, bottom))
        elif self.layout in ("r", "l"):
            occ_min, occ_max = _get_rectangular_tip_slot_occupied_bounds(
                self.ntable[:, 1],
                1.0,
            )
            # Once the occupied slot corners define the orthogonal coordinates,
            # only the outer stroke pad belongs on those corner coordinates.
            x_coords = np.repeat(x_coords, 2)
            y_coords = np.concatenate((occ_min[shown], occ_max[shown]))
            left = np.concatenate((left, left))
            right = np.concatenate((right, right))
            top = np.concatenate((np.zeros(ntips), np.full(ntips, -stroke_pad)))
            bottom = np.concatenate((np.full(ntips, stroke_pad), np.zeros(ntips)))

        heading = self.label_geometry()
        if heading is not None:
            anchor, shift, bounds = heading
            x_coords = np.append(x_coords, anchor[0])
            y_coords = np.append(y_coords, anchor[1])
            left = np.append(left, bounds[0] + shift[0])
            right = np.append(right, bounds[1] + shift[0])
            top = np.append(top, bounds[2] + shift[1])
            bottom = np.append(bottom, bounds[3] + shift[1])

        coords = tuple(x_coords.copy() if ax == "x" else y_coords.copy() for ax in axes)
        extents = (left, right, top, bottom)
        return coords, extents


def _visible_stroke_pad(style: Mapping[str, Any]) -> float:
    """Return a conservative fit pad for visible stroke width."""
    stroke = style.get("stroke")
    if stroke is None or str(stroke).strip().lower() == "none":
        return 0.0

    value = style.get("stroke-width", 1.0)
    if isinstance(value, (int, float)):
        return max(0.0, float(value))

    text = str(value).strip().lower()
    if text.endswith("px"):
        text = text[:-2]
    try:
        return max(0.0, float(text))
    except ValueError:
        return 1.0


def _visible_line_pad(style: Mapping[str, Any]) -> float:
    """Return half the visible stroke width for open line annotations."""
    return 0.5 * _visible_stroke_pad(style)


class AnnotationTipBarMark(Mark):
    """Polygon path annotation mark for tip-aligned bar rendering."""

    def __init__(
        self,
        ntable: np.ndarray,
        root_xy: np.ndarray,
        host_tree_mark: Mark | None,
        layout: str,
        offset: float,
        width: float,
        show: np.ndarray,
        values: np.ndarray,
        value_min: float,
        value_max: float,
        max_bar_depth: float,
        bar_depths: np.ndarray,
        colors: np.ndarray | None,
        fill_color: Any,
        opacity: np.ndarray | None,
        hover_labels: np.ndarray | None,
        style: Mapping[str, Any],
    ):
        Mark.__init__(self, annotation=False)
        self._coordinate_axes = ["x", "y"]
        self.ntable = ntable
        self.root_xy = root_xy
        self.host_tree_mark = host_tree_mark
        self.layout = layout
        self.offset = offset
        self.width = width
        self.show = show
        self.values = values
        self.data = values
        self.value_min = value_min
        self.value_max = value_max
        self.max_bar_depth = max_bar_depth
        self.bar_depths = bar_depths
        self.colors = colors
        self.fill_color = fill_color
        self.opacity = opacity
        self.hover_labels = hover_labels
        self.style = style
        self.tip_indices = np.array([], dtype=int)
        self.paths: list[str] = []
        self.slot_min = np.array([], dtype=float)
        self.slot_max = np.array([], dtype=float)
        self.occupied_min = np.array([], dtype=float)
        self.occupied_max = np.array([], dtype=float)
        self.slot_kind = ""
        self._cached_raw_domain: dict[str, tuple[float | None, float | None]] = {}
        self._cached_extents_xy: tuple[np.ndarray, ...] | None = None
        self._cached_coords_xy: tuple[np.ndarray, np.ndarray] = (
            self.ntable[:, 0].copy(),
            self.ntable[:, 1].copy(),
        )

    def domain(self, axis: str) -> Tuple[float | None, float | None]:
        """Return shown bar domains using occupied rectangular corners when needed."""
        cached = self._cached_raw_domain.get(axis)
        if cached is not None:
            return cached

        shown = _shown_tip_indices(self.show)
        if shown.size == 0:
            return (None, None)

        rect_domain = _get_rectangular_tip_rect_domain(
            ntable=self.ntable,
            layout=self.layout,
            show=self.show,
            fill_width=float(self.width),
            axis=axis,
        )
        if rect_domain is not None:
            self._cached_raw_domain[axis] = rect_domain
            return rect_domain

        index = self._coordinate_axes.index(axis)
        domain = toyplot.data.minimax(self.ntable[shown, index])
        cached = (float(domain[0]), float(domain[1]))
        self._cached_raw_domain[axis] = cached
        return cached

    def _get_cached_extents_xy(self) -> tuple[np.ndarray, ...]:
        """Return immutable cached extents for repeated finalize passes."""
        if self._cached_extents_xy is not None:
            return self._cached_extents_xy

        ntips = self.ntable.shape[0]
        a0 = np.repeat(float(self.offset), ntips)
        a1 = a0 + np.asarray(self.bar_depths, dtype=float)
        min_d = np.minimum(a0, a1)
        max_d = np.maximum(a0, a1)
        stroke_pad = _visible_stroke_pad(self.style)

        left = np.zeros(ntips, dtype=float)
        right = np.zeros(ntips, dtype=float)
        top = np.zeros(ntips, dtype=float)
        bottom = np.zeros(ntips, dtype=float)

        # Convert outward bar depth into Cartesian extents relative to each tip
        # anchor: r/l consume x-range, while u/d consume y-range.
        if self.layout == "r":
            left = np.minimum(0.0, min_d) - stroke_pad
            right = np.maximum(0.0, max_d) + stroke_pad
            top[:] = -stroke_pad
            bottom[:] = stroke_pad
        elif self.layout == "l":
            left = -np.maximum(0.0, max_d) - stroke_pad
            right = -np.minimum(0.0, min_d) + stroke_pad
            top[:] = -stroke_pad
            bottom[:] = stroke_pad
        elif self.layout == "d":
            left[:] = -stroke_pad
            right[:] = stroke_pad
            top = np.minimum(0.0, min_d) - stroke_pad
            bottom = np.maximum(0.0, max_d) + stroke_pad
        elif self.layout == "u":
            left[:] = -stroke_pad
            right[:] = stroke_pad
            # Canvas y increases downward, so upward bars become negative top
            # extents with the mirrored bottom bound near the anchor point.
            top = -np.maximum(0.0, max_d) - stroke_pad
            bottom = -np.minimum(0.0, min_d) + stroke_pad
        else:
            reach = np.maximum(np.abs(min_d), np.abs(max_d)) + stroke_pad
            left = -reach
            right = reach
            top = -reach
            bottom = reach
        self._cached_extents_xy = (left, right, top, bottom)
        return self._cached_extents_xy

    def extents(
        self,
        axis: str | Sequence[str],
    ) -> Tuple[Tuple[np.ndarray], Tuple[np.ndarray]]:
        """Return layout-aware extents for bar offset / depth in px units."""
        axes = (
            [axis]
            if isinstance(axis, str) and axis in self._coordinate_axes
            else list(axis)
        )
        shown = _shown_tip_indices(self.show)
        x_coords = self._cached_coords_xy[0][shown].copy()
        y_coords = self._cached_coords_xy[1][shown].copy()
        left, right, top, bottom = (
            arr[shown].copy() for arr in self._get_cached_extents_xy()
        )

        if self.layout in ("u", "d"):
            occ_min, occ_max = _get_rectangular_tip_slot_occupied_bounds(
                self.ntable[:, 0],
                float(self.width),
            )
            stroke_pad = _visible_stroke_pad(self.style)
            x_coords = np.concatenate((occ_min[shown], occ_max[shown]))
            y_coords = np.repeat(y_coords, 2)
            left = np.concatenate(
                (np.full(shown.size, -stroke_pad), np.zeros(shown.size))
            )
            right = np.concatenate(
                (np.zeros(shown.size), np.full(shown.size, stroke_pad))
            )
            top = np.concatenate((top, top))
            bottom = np.concatenate((bottom, bottom))
        elif self.layout in ("r", "l"):
            occ_min, occ_max = _get_rectangular_tip_slot_occupied_bounds(
                self.ntable[:, 1],
                float(self.width),
            )
            stroke_pad = _visible_stroke_pad(self.style)
            x_coords = np.repeat(x_coords, 2)
            y_coords = np.concatenate((occ_min[shown], occ_max[shown]))
            left = np.concatenate((left, left))
            right = np.concatenate((right, right))
            top = np.concatenate(
                (np.zeros(shown.size), np.full(shown.size, -stroke_pad))
            )
            bottom = np.concatenate(
                (np.full(shown.size, stroke_pad), np.zeros(shown.size))
            )

        coords = tuple(x_coords.copy() if ax == "x" else y_coords.copy() for ax in axes)
        extents = (left, right, top, bottom)
        return coords, extents

    def get_companion_scale_spec(
        self,
        axes,
        *,
        axis: str = "auto",
        padding: float = 15.0,
    ):
        """Return companion scale metadata for rendering a mark ruler."""
        from toytree.drawing.src.axes.scale_axes import CompanionScaleSpec
        from toytree.drawing.src.axes.scale_bar import (
            _get_linear_tip_bar_scale_bounds_finalized,
            _resolve_tip_bar_scale_axis,
            _resolve_tip_bar_scale_domain,
            _validate_scale_padding,
        )
        from toytree.utils import ToytreeError

        resolved_axis = _resolve_tip_bar_scale_axis(self, axis)
        resolved_padding = _validate_scale_padding(padding, "mark")
        tmin = float(self.value_min)
        tmax = float(self.value_max)
        if tmax <= tmin:
            raise ToytreeError(
                "Tip-bar data have zero range; add_axes_scale_bar_to_mark() "
                "requires at least two distinct values."
            )
        # Left / down bars extend away from the tree on the opposite side of
        # the plotting axis, so they use a signed internal domain while still
        # labeling the public outward depths as positive values.
        domain_min, domain_max, locator_sign = _resolve_tip_bar_scale_domain(
            self,
            tmax,
        )
        return CompanionScaleSpec(
            key="mark",
            axis=resolved_axis,
            data_domain=(float(domain_min), float(domain_max)),
            locator_domain=(float(tmin), float(tmax)),
            bounds_getter=lambda: _get_linear_tip_bar_scale_bounds_finalized(
                axes,
                self,
                resolved_padding,
            ),
            label_midpoint=0.5 * float(domain_min + domain_max),
            locator_sign=float(locator_sign),
        )


class AnnotationTipPathMark(Mark):
    """Path annotation mark for tip-anchored line rendering."""

    def __init__(
        self,
        ntable: np.ndarray,
        host_tree_mark: Mark | None,
        layout: str,
        ends: np.ndarray | None,
        spans: np.ndarray,
        pixel_depth: float | None,
        offset_start: float,
        offset_end: float,
        offset_span: float,
        show: np.ndarray,
        data: np.ndarray,
        value_min: float,
        value_max: float,
        colors: np.ndarray | None,
        stroke_color: Any,
        opacity: np.ndarray | None,
        hover_labels: np.ndarray | None,
        bezier_fractions: tuple[float, float],
        style: Mapping[str, Any],
    ):
        Mark.__init__(self, annotation=False)
        self._coordinate_axes = ["x", "y"]
        self.ntable = ntable
        self.host_tree_mark = host_tree_mark
        self.layout = layout
        self.ends = None if ends is None else np.asarray(ends, dtype=float)
        self.spans = np.asarray(spans, dtype=float)
        self.pixel_depth = None if pixel_depth is None else float(pixel_depth)
        self.offset_start = float(offset_start)
        self.offset_end = float(offset_end)
        self.offset_span = float(offset_span)
        self.show = show
        self.data = data
        self.value_min = value_min
        self.value_max = value_max
        self.max_path_depth = self.pixel_depth
        self.colors = colors
        self.stroke_color = stroke_color
        self.opacity = opacity
        self.hover_labels = hover_labels
        self.bezier_fractions = bezier_fractions
        self.style = style
        self.tip_indices = np.array([], dtype=int)
        self.paths: list[str] = []

        # alias for user-access from Mark
        self.depth = self.pixel_depth

    def _get_path_anchor_coords(
        self,
        shown: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return start / end anchor coordinates in data space."""
        start_x = np.asarray(self.ntable[shown, 0], dtype=float)
        start_y = np.asarray(self.ntable[shown, 1], dtype=float)
        end_x = start_x.copy()
        end_y = start_y.copy()
        spans = np.asarray(self.spans[shown], dtype=float)
        ends = None if self.ends is None else np.asarray(self.ends[shown], dtype=float)

        if self.layout in ("r", "l"):
            if ends is not None:
                end_x = ends
            end_y = spans
        elif self.layout in ("u", "d"):
            end_x = spans
            if ends is not None:
                end_y = ends
        else:
            raise ValueError(f"Unsupported tip-path layout: {self.layout!r}")
        return start_x, start_y, end_x, end_y

    def domain(self, axis: str) -> Tuple[float | None, float | None]:
        """Return the raw domain of visible path endpoints."""
        shown = _shown_tip_indices(self.show)
        if shown.size == 0:
            return (None, None)
        start_x, start_y, end_x, end_y = self._get_path_anchor_coords(shown)
        if axis == "x":
            domain = toyplot.data.minimax(np.concatenate((start_x, end_x)))
        else:
            domain = toyplot.data.minimax(np.concatenate((start_y, end_y)))
        return float(domain[0]), float(domain[1])

    def _get_endpoint_offsets_xy(
        self,
        shown: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return endpoint offsets from each anchor in Cartesian px axes."""
        ntips = shown.size
        depth0 = np.repeat(float(self.offset_start), ntips)
        depth1 = np.repeat(float(self.offset_end), ntips)
        if self.ends is None:
            depth1 = depth1 + float(self.pixel_depth)
        span = np.repeat(float(self.offset_span), ntips)

        if self.layout == "r":
            return depth0, depth1, span, span
        if self.layout == "l":
            return -depth0, -depth1, span, span
        if self.layout == "u":
            return span, span, -depth0, -depth1
        if self.layout == "d":
            return span, span, depth0, depth1
        raise ValueError(f"Unsupported tip-path layout: {self.layout!r}")

    def _get_rendered_endpoints_px(
        self,
        axes,
        shown: np.ndarray | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return rendered start/end points in Cartesian pixel coordinates."""
        if shown is None:
            shown = _shown_tip_indices(self.show)
        shown = np.asarray(shown, dtype=int)
        if shown.size == 0:
            zeros = np.zeros(0, dtype=float)
            return shown, zeros, zeros, zeros, zeros

        start_x, start_y, end_x, end_y = self._get_path_anchor_coords(shown)
        x0, x1, y0, y1 = self._get_endpoint_offsets_xy(shown)
        start_x_px = np.asarray(axes.project("x", start_x), dtype=float) + x0
        start_y_px = np.asarray(axes.project("y", start_y), dtype=float) + y0
        end_x_px = np.asarray(axes.project("x", end_x), dtype=float) + x1
        end_y_px = np.asarray(axes.project("y", end_y), dtype=float) + y1
        return shown, start_x_px, start_y_px, end_x_px, end_y_px

    def extents(
        self,
        axis: str | Sequence[str],
    ) -> Tuple[Tuple[np.ndarray], Tuple[np.ndarray]]:
        """Return pixel-space extents from path offsets and visible stroke."""
        axes = (
            [axis]
            if isinstance(axis, str) and axis in self._coordinate_axes
            else list(axis)
        )
        shown = _shown_tip_indices(self.show)
        if shown.size == 0:
            x_coords = np.zeros(0, dtype=float)
            y_coords = np.zeros(0, dtype=float)
            coords = tuple(
                x_coords.copy() if ax == "x" else y_coords.copy() for ax in axes
            )
            zeros = np.zeros(0, dtype=float)
            return coords, (zeros, zeros, zeros, zeros)

        line_pad = _visible_line_pad(self.style)
        start_x, start_y, end_x, end_y = self._get_path_anchor_coords(shown)
        x0, x1, y0, y1 = self._get_endpoint_offsets_xy(shown)

        # Expose both data-space endpoints so Toyplot can project the absolute
        # span-axis end positions through the active axis scale; only the
        # overlay offsets remain as pure pixel extents.
        x_coords = np.concatenate((start_x, end_x))
        y_coords = np.concatenate((start_y, end_y))
        left = np.concatenate((x0 - line_pad, x1 - line_pad))
        right = np.concatenate((x0 + line_pad, x1 + line_pad))
        top = np.concatenate((y0 - line_pad, y1 - line_pad))
        bottom = np.concatenate((y0 + line_pad, y1 + line_pad))
        coords = tuple(x_coords.copy() if ax == "x" else y_coords.copy() for ax in axes)
        return coords, (left, right, top, bottom)


class AnnotationTipLabelMark(Mark):
    """Text annotation mark with per-tip styles and exact text extents."""

    def __init__(
        self,
        ntable: np.ndarray,
        labels: np.ndarray,
        angles: np.ndarray,
        colors: np.ndarray | None,
        opacity: np.ndarray,
        styles: Sequence[Mapping[str, Any]],
    ):
        Mark.__init__(self, annotation=False)
        self._coordinate_axes = ["x", "y"]
        self.ntable = ntable
        self.labels = labels
        self.angles = angles
        self.colors = colors
        self.opacity = opacity
        self.styles = [dict(i) for i in styles]

    def domain(self, axis: str) -> Tuple[float, float]:
        """Return domain based on tip coordinates."""
        index = self._coordinate_axes.index(axis)
        return toyplot.data.minimax(self.ntable[:, index])

    def extents(
        self, axis: str | Sequence[str]
    ) -> Tuple[Tuple[np.ndarray], Tuple[np.ndarray]]:
        """Return exact per-tip text extents for the final angle and style."""
        axes = [axis] if isinstance(axis, str) else list(axis)
        coords = tuple(self.ntable[:, self._coordinate_axes.index(ax)] for ax in axes)

        nvals = self.ntable.shape[0]
        left = np.zeros(nvals, dtype=float)
        right = np.zeros(nvals, dtype=float)
        top = np.zeros(nvals, dtype=float)
        bottom = np.zeros(nvals, dtype=float)
        for idx in range(nvals):
            ext = toyplot.text.extents(
                [str(self.labels[idx])],
                [float(self.angles[idx])],
                self.styles[idx],
            )
            left[idx] = ext[0][0]
            right[idx] = ext[1][0]
            top[idx] = ext[2][0]
            bottom[idx] = ext[3][0]
        return coords, (left, right, top, bottom)
