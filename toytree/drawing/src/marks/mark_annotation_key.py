"""Cartesian legend / color-scale mark with measured pixel extents."""

from __future__ import annotations

import numpy as np
import toyplot.text
import toyplot.units
from toyplot.mark import Mark


class AnnotationKeyMark(Mark):
    """One data anchor and structured pixel primitives sharing a bounding box."""

    def __init__(self, anchor, primitives, shift, kind):
        super().__init__(annotation=False)
        self._coordinate_axes = ["x", "y"]
        self.anchor = np.asarray(anchor, dtype=float)
        self.primitives = primitives
        self.shift = np.asarray(shift, dtype=float)
        self.kind = kind
        self.bounds = primitive_bounds(primitives)

    def domain(self, axis):
        """Return the fixed data anchor on the requested Cartesian axis."""
        value = self.anchor[self._coordinate_axes.index(axis)]
        return value, value

    def extents(self, axes):
        """Return full pixel bounds relative to the data anchor."""
        coordinates = tuple(
            np.array([self.anchor[self._coordinate_axes.index(i)]]) for i in axes
        )
        left, right, top, bottom = self.bounds
        dx, dy = self.shift
        return coordinates, tuple(
            np.array([i]) for i in (left + dx, right + dx, top + dy, bottom + dy)
        )


class AnnotationColorScaleMark(AnnotationKeyMark):
    """A color rectangle whose length is either data-anchored or fixed in px.

    For automatic length, primitive geometry stores only pixel components.
    A parallel list of fractions locates each primitive along the selected
    tree dimension. Separating these components avoids measuring a pixel
    length before Cartesian fitting has finished changing the projection.
    """

    def __init__(
        self,
        anchor,
        primitives,
        shift,
        kind,
        *,
        scale_axis,
        data_domain,
        fractions,
        length,
        offset,
        explicit_position,
    ):
        super().__init__(anchor, primitives, shift, kind)
        self.scale_axis = scale_axis
        self.fractions = fractions
        self.length = length
        along = self._coordinate_axes.index(scale_axis)

        # Center the rectangle itself, not the combined text bounding box.
        # A data position moves this center; otherwise use the tree endpoints.
        if not explicit_position:
            self.anchor[along] = np.mean(data_domain)
        half_span = (data_domain[1] - data_domain[0]) / 2
        self.data_domain = self.anchor[along] + np.array([-half_span, half_span])
        self.shift[along] = offset[along] - (0 if length is None else length / 2)
        if explicit_position:
            across = 1 - along
            thickness = primitives[0][1][across + 2]
            self.shift[across] = offset[across] - thickness / 2

    def domain(self, axis):
        """Include both tree-aligned endpoints when using automatic length."""
        if self.length is None and axis == self.scale_axis:
            return tuple(self.data_domain)
        return super().domain(axis)

    def extents(self, axes):
        """Measure pixel decorations at their own data-coordinate anchors."""
        if self.length is not None:
            return super().extents(axes)

        along = self._coordinate_axes.index(self.scale_axis)
        coordinates, boxes = [], []
        low, high = self.data_domain
        for primitive, fractions in zip(self.primitives, self.fractions):
            bounds = primitive_bounds([primitive])
            # Rectangles have two endpoints; a tick or label has one.
            # Since the long dimension is represented by data anchors, only
            # stroke, thickness, and text overhang contribute pixel extents.
            for fraction in fractions:
                anchor = self.anchor.copy()
                fraction = 1 - fraction if along == 1 else fraction
                anchor[along] = low + fraction * (high - low)
                coordinates.append(anchor)
                boxes.append(bounds + self.shift[[0, 0, 1, 1]])
        coordinates = np.asarray(coordinates)
        boxes = np.asarray(boxes)
        return tuple(
            coordinates[:, self._coordinate_axes.index(i)] for i in axes
        ), tuple(boxes.T)

    def render_geometry(self, axes):
        """Resolve automatic length from the finalized Cartesian projection."""
        if self.length is not None:
            return self.primitives, self.shift

        along = self._coordinate_axes.index(self.scale_axis)
        endpoints = axes.project(self.scale_axis, self.data_domain)
        shift = self.shift.copy()
        # Use the projected midpoint so even nonlinear projections retain
        # endpoint alignment, rather than projecting the data midpoint.
        shift[along] += min(endpoints) - axes.project(
            self.scale_axis, self.anchor[along]
        )
        primitives = []
        for primitive, fractions in zip(self.primitives, self.fractions):
            kind, geometry, style, *extra = primitive
            geometry = list(geometry)
            if kind == "text":
                indices = [along]
            else:
                indices = [along, along + 2]
            # Project each fractional data anchor independently. This keeps
            # tick and title anchors consistent with the extents calculation.
            for index, fraction in zip(indices, fractions):
                data_fraction = 1 - fraction if along == 1 else fraction
                value = self.data_domain[0] + data_fraction * np.ptp(self.data_domain)
                geometry[index] += float(
                    axes.project(self.scale_axis, value) - min(endpoints)
                )
            primitives.append((kind, tuple(geometry), style, *extra))
        return primitives, shift


def primitive_bounds(primitives):
    """Measure the same text / geometry used by the SVG renderer."""
    boxes = []
    for item in primitives:
        kind, geometry, style = item[:3]
        pad = float(style.get("stroke-width", 0)) / 2
        if kind == "text":
            x, y, text = geometry
            ext = toyplot.text.extents([text], [0], style)
            # Toyplot moves glyph baselines during rendering but does not
            # include that movement in text.extents(). Apply the parent style
            # shift here so axes fitting reserves the actual text footprint.
            font_size = toyplot.units.convert(
                style.get("font-size", 12), target="px", default="px"
            )
            baseline_shift = toyplot.units.convert(
                style.get("baseline-shift", 0),
                target="px",
                default="px",
                reference=font_size,
            )
            ext[2][:] -= baseline_shift
            ext[3][:] -= baseline_shift
            boxes.append((x + ext[0][0], x + ext[1][0], y + ext[2][0], y + ext[3][0]))
        elif kind == "symbol":
            x, y, size, shape = geometry
            # Rectangular and rotated square markers need their full footprint.
            width = height = size
            if shape.startswith("r"):
                width, height = (size * float(i) for i in shape[1:].split("x"))
            elif shape == "d":
                width = height = size * np.sqrt(2)
            boxes.append(
                (
                    x - width / 2 - pad,
                    x + width / 2 + pad,
                    y - height / 2 - pad,
                    y + height / 2 + pad,
                )
            )
        else:
            x1, y1, x2, y2 = geometry
            boxes.append(
                (
                    min(x1, x2) - pad,
                    max(x1, x2) + pad,
                    min(y1, y2) - pad,
                    max(y1, y2) + pad,
                )
            )
    values = np.asarray(boxes)
    return np.array(
        [values[:, 0].min(), values[:, 1].max(), values[:, 2].min(), values[:, 3].max()]
    )
