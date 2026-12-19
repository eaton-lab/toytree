#!/usr/bin/env python

"""Polygon mark and renderer used by the experimental demography drawing.

Kept independent of demography so other private drawing code can reuse it."""

import functools
import xml.etree.ElementTree as xml
from typing import List, Tuple

import numpy as np
import toyplot.html
from multipledispatch import dispatch
from toyplot.mark import Mark

from toytree.color import ToyColor, concat_style_fix_color


class Polygon(Mark):
    """Closed polygon with data-space coordinates and CSS paint styles."""

    def __init__(self, points: np.ndarray, **kwargs):
        Mark.__init__(self, annotation=kwargs.get("annotation", False))

        self._coordinate_axes: List[str] = ["x", "y"]
        self._table = points
        # self.points: str = self._points_to_str(points)
        self.stroke: str = kwargs.get("stroke", "black")
        self.stroke_width: float = kwargs.get("stroke_width", 2)
        self.stroke_opacity: float = kwargs.get("stroke_opacity", 1)
        self.stroke_opacity: float = kwargs.get("stroke-opacity", self.stroke_opacity)

        self.fill: str = kwargs.get("fill", ToyColor("black"))
        self.fill_opacity: float = kwargs.get("fill_opacity", 0.5)
        self.fill_opacity: float = kwargs.get("fill-opacity", self.fill_opacity)

    def domain(self, axis: str) -> np.ndarray:
        """Return position of Marks on a coordinate axis."""
        index = self._coordinate_axes.index(axis)
        domain = toyplot.data.minimax(self._table[:, index])
        return domain

    def extents(self, axes: List[str]) -> Tuple[np.ndarray, np.ndarray]:
        """Return extent of Marks extending from their coordinates."""
        extents = [np.zeros(self._table.shape[0]) for i in range(4)]
        return tuple(self._table.T), tuple(extents)


# ---------------------------------------------------------------------
# Register multipledispatch to use the toyplot.html namespace
dispatch = functools.partial(dispatch, namespace=toyplot.html._namespace)


# register a _render function for ToyTreeMark objects
@dispatch(toyplot.coordinates.Cartesian, Polygon, toyplot.html.RenderContext)
def _render(axes, mark, context):
    RenderPolygon(axes, mark, context)


# ---------------------------------------------------------------------


class RenderPolygon:
    """Project polygon vertices and emit one SVG element."""

    def __init__(self, axes, mark, context):
        self.axes = axes
        self.mark = mark
        self.context = context

        self.mark_xml: xml.SubElement = xml.SubElement(
            context.parent,
            "g",
            id=context.get_id(self.mark),
            attrib={"class": "toytree-Polygon"},
        )

        xproj = self.axes.project("x", self.mark._table[:, 0])
        yproj = self.axes.project("y", self.mark._table[:, 1])
        points = " ".join([f"{i[0]},{i[1]}" for i in zip(xproj, yproj)])
        xml.SubElement(
            self.mark_xml,
            "polygon",
            points=points,
            style=concat_style_fix_color(
                {
                    "fill": self.mark.fill,
                    "fill-opacity": self.mark.fill_opacity,
                    "stroke": self.mark.stroke,
                    "stroke-width": self.mark.stroke_width,
                    "stroke-opacity": self.mark.stroke_opacity,
                }
            ),
        )
