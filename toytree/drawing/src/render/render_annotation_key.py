"""Render annotation keys directly inside their host Cartesian."""

import functools
import xml.etree.ElementTree as xml

import numpy as np
import toyplot.html
import toyplot.marker
from multipledispatch import dispatch

from toytree.color import ToyColor
from toytree.color.src.concat import concat_style_fix_color
from toytree.drawing.src.marks.mark_annotation_key import AnnotationKeyMark

from .render_marker import render_marker
from .svg_defs import LinearGradient, LinearGradientStop, ensure_linear_gradients

dispatch = functools.partial(dispatch, namespace=toyplot.html._namespace)


@dispatch(toyplot.coordinates.Cartesian, AnnotationKeyMark, toyplot.html.RenderContext)
def _render(axes, mark, context):
    # Automatic color scales resolve their data-aligned length only after
    # axes fitting. Legends and fixed-size keys already have pixel geometry.
    if hasattr(mark, "render_geometry"):
        primitives, shift = mark.render_geometry(axes)
    else:
        primitives, shift = mark.primitives, mark.shift
    x = float(axes.project("x", mark.anchor[0])) + shift[0]
    y = float(axes.project("y", mark.anchor[1])) + shift[1]
    group = xml.SubElement(
        context.parent,
        "g",
        {
            "id": context.get_id(mark),
            "class": f"toytree-Annotation-{mark.kind}",
            "transform": f"translate({x},{y})",
        },
    )
    for index, item in enumerate(primitives):
        kind, geometry, style = item[:3]
        style = dict(style)
        if kind == "text":
            px, py, label = geometry
            toyplot.html._draw_text(group, label, x=px, y=py, style=style)
            continue
        if kind == "symbol":
            px, py, size, shape = geometry
            symbol = toyplot.marker.create(shape=shape, size=size, mstyle=style)
            symbol_group = xml.SubElement(
                group,
                "g",
                {
                    "transform": f"translate({px},{py})",
                    "style": concat_style_fix_color(style),
                },
            )
            render_marker(symbol_group, symbol)
            continue
        x1, y1, x2, y2 = geometry
        if kind == "gradient":
            colors, vertical = item[3:]
            gid = f"{context.get_id(mark)}-gradient-{index}"
            stops = []
            for offset, color in zip(np.linspace(0, 100, len(colors)), colors):
                color = ToyColor(color)
                stops.append(
                    LinearGradientStop(f"{offset}%", color.rgb_css, color.rgba[3])
                )
            attrs = (
                {"x1": "0%", "x2": "0%", "y1": "100%", "y2": "0%"} if vertical else {}
            )
            ensure_linear_gradients(context, [LinearGradient(gid, stops, attrs)])
            style["fill"] = f"url(#{gid})"
        fill = style.pop("fill", None) if kind == "gradient" else None
        attrs = {"style": concat_style_fix_color(style)}
        if fill is not None:
            # URL fills bypass solid-color formatting. Retain the rectangle's
            # fill opacity independently of the stops and the border stroke.
            attrs["style"] += f";fill:{fill}"
            if style.get("fill-opacity") is not None:
                attrs["style"] += f";fill-opacity:{style['fill-opacity']}"
        if kind == "line":
            attrs.update(x1=str(x1), y1=str(y1), x2=str(x2), y2=str(y2))
            xml.SubElement(group, "line", attrs)
        else:
            attrs.update(x=str(x1), y=str(y1), width=str(x2 - x1), height=str(y2 - y1))
            xml.SubElement(group, "rect", attrs)
