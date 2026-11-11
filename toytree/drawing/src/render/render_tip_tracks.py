"""Render registration and SVG emission for tip-track marks."""

import functools
import xml.etree.ElementTree as xml

import numpy as np
import toyplot.html
from multipledispatch import dispatch
from toyplot.coordinates import Cartesian

from toytree.color import ToyColor
from toytree.color.src.concat import concat_style_fix_color
from toytree.drawing.src.geometry.tip_paths import (
    _build_circular_bar_paths_px,
    _build_circular_tile_paths_px,
    _build_rectangular_bar_paths_px,
    _build_rectangular_tile_paths_px,
    _build_rectangular_tip_paths_px,
)
from toytree.drawing.src.marks.mark_tip_tracks import (
    AnnotationTipBarMark,
    AnnotationTipLabelMark,
    AnnotationTipPathMark,
    AnnotationTipTileMark,
)
from toytree.drawing.src.render.render_text import render_text
from toytree.layout.src.layout_circular import _parse_circular_layout

dispatch = functools.partial(dispatch, namespace=toyplot.html._namespace)


@dispatch(
    toyplot.coordinates.Cartesian,
    AnnotationTipTileMark,
    toyplot.html.RenderContext,
)
def _render(axes, mark, context):
    render_tip_tiles(axes, mark, context)


@dispatch(
    toyplot.coordinates.Cartesian,
    AnnotationTipBarMark,
    toyplot.html.RenderContext,
)
def _render(axes, mark, context):
    render_tip_bars(axes, mark, context)


@dispatch(
    toyplot.coordinates.Cartesian,
    AnnotationTipPathMark,
    toyplot.html.RenderContext,
)
def _render(axes, mark, context):
    render_tip_paths(axes, mark, context)


@dispatch(
    toyplot.coordinates.Cartesian,
    AnnotationTipLabelMark,
    toyplot.html.RenderContext,
)
def _render(axes, mark, context):
    render_tip_labels(axes, mark, context)


def render_tip_tiles(
    axes: Cartesian,
    mark: AnnotationTipTileMark,
    context: toyplot.html.RenderContext,
) -> None:
    """Render tip tile path annotations from data-space coords + px parameters."""
    tips_x_px = axes.project("x", mark.ntable[:, 0])
    tips_y_px = axes.project("y", mark.ntable[:, 1])

    if mark.layout in ("r", "l", "u", "d"):
        paths_all, slot_min_all, slot_max_all = _build_rectangular_tile_paths_px(
            tips_x_px=tips_x_px,
            tips_y_px=tips_y_px,
            layout=mark.layout,
            offset=float(mark.offset),
            depth=float(mark.depth),
        )
        slot_kind = "span"
    else:
        root_x_px = float(axes.project("x", float(mark.root_xy[0])))
        root_y_px = float(axes.project("y", float(mark.root_xy[1])))
        _, _, _, is_full_circle = _parse_circular_layout(mark.layout)
        paths_all, slot_min_all, slot_max_all = _build_circular_tile_paths_px(
            tips_x_px=tips_x_px,
            tips_y_px=tips_y_px,
            root_x_px=root_x_px,
            root_y_px=root_y_px,
            wrap=is_full_circle,
            offset=float(mark.offset),
            depth=float(mark.depth),
        )
        slot_kind = "angle"

    tip_indices = np.where(mark.show)[0].astype(int)
    paths = [paths_all[i] for i in tip_indices]
    slot_min = slot_min_all[tip_indices]
    slot_max = slot_max_all[tip_indices]

    # Persist computed geometry for tests / introspection.
    mark.tip_indices = tip_indices
    mark.paths = paths
    mark.slot_min = slot_min
    mark.slot_max = slot_max
    mark.slot_kind = slot_kind

    group_xml = xml.SubElement(
        context.parent,
        "g",
        id=context.get_id(mark),
        attrib={"class": "toytree-Annotation-TipTiles"},
        style=concat_style_fix_color(mark.style),
    )

    for idx, path in enumerate(paths):
        path_style = dict(mark.style)
        if mark.colors is None:
            color = mark.fill_color
        else:
            color = ToyColor(mark.colors[tip_indices[idx]])
        path_style["fill"] = color.rgb
        path_style["fill-opacity"] = float(mark.opacity[tip_indices[idx]])
        xml.SubElement(
            group_xml,
            "path",
            id=f"TipTile-{idx}",
            d=path,
            style=concat_style_fix_color(path_style),
        )

    heading = mark.label_geometry()
    if heading is not None:
        anchor, shift, _ = heading
        render_text(
            root=group_xml,
            text=mark.label,
            xpos=float(axes.project("x", anchor[0])) + shift[0],
            ypos=float(axes.project("y", anchor[1])) + shift[1],
            angle=mark.label_angle,
            style=mark.label_style,
            attributes={"class": "toytree-Annotation-TileLabel"},
        )


def render_tip_bars(
    axes: Cartesian,
    mark: AnnotationTipBarMark,
    context: toyplot.html.RenderContext,
) -> None:
    """Render tip bar path annotations from data-space coords + px parameters."""
    tips_x_px = axes.project("x", mark.ntable[:, 0])
    tips_y_px = axes.project("y", mark.ntable[:, 1])

    if mark.layout in ("r", "l", "u", "d"):
        (
            paths_all,
            slot_min_all,
            slot_max_all,
            occupied_min_all,
            occupied_max_all,
        ) = _build_rectangular_bar_paths_px(
            tips_x_px=tips_x_px,
            tips_y_px=tips_y_px,
            layout=mark.layout,
            offset=float(mark.offset),
            widths=np.asarray(mark.bar_depths, dtype=float),
            fill_width=float(mark.width),
        )
        slot_kind = "span"
    else:
        root_x_px = float(axes.project("x", float(mark.root_xy[0])))
        root_y_px = float(axes.project("y", float(mark.root_xy[1])))
        _, _, _, is_full_circle = _parse_circular_layout(mark.layout)
        (
            paths_all,
            slot_min_all,
            slot_max_all,
            occupied_min_all,
            occupied_max_all,
        ) = _build_circular_bar_paths_px(
            tips_x_px=tips_x_px,
            tips_y_px=tips_y_px,
            root_x_px=root_x_px,
            root_y_px=root_y_px,
            wrap=is_full_circle,
            offset=float(mark.offset),
            depths=np.asarray(mark.bar_depths, dtype=float),
            fill_width=float(mark.width),
        )
        slot_kind = "angle"

    tip_indices = np.where(mark.show)[0].astype(int)
    paths = [paths_all[i] for i in tip_indices]
    slot_min = slot_min_all[tip_indices]
    slot_max = slot_max_all[tip_indices]
    occupied_min = occupied_min_all[tip_indices]
    occupied_max = occupied_max_all[tip_indices]

    mark.tip_indices = tip_indices
    mark.paths = paths
    mark.slot_min = slot_min
    mark.slot_max = slot_max
    mark.occupied_min = occupied_min
    mark.occupied_max = occupied_max
    mark.slot_kind = slot_kind

    group_xml = xml.SubElement(
        context.parent,
        "g",
        id=context.get_id(mark),
        attrib={"class": "toytree-Annotation-TipBars"},
        style=concat_style_fix_color(mark.style),
    )

    for idx, path in enumerate(paths):
        path_style = dict(mark.style)
        if mark.colors is None:
            color = mark.fill_color
        else:
            color = ToyColor(mark.colors[tip_indices[idx]])
        path_style["fill"] = color.rgb
        if mark.opacity is not None:
            path_style["fill-opacity"] = float(mark.opacity[tip_indices[idx]])
        path_xml = xml.SubElement(
            group_xml,
            "path",
            id=f"TipBar-{idx}",
            d=path,
            style=concat_style_fix_color(path_style),
        )
        if mark.hover_labels is not None:
            xml.SubElement(path_xml, "title").text = str(
                mark.hover_labels[tip_indices[idx]]
            )


def render_tip_paths(
    axes: Cartesian,
    mark: AnnotationTipPathMark,
    context: toyplot.html.RenderContext,
) -> None:
    """Render rectangular tip-anchored path annotations."""
    tip_indices, start_x_px, start_y_px, end_x_px, end_y_px = (
        mark._get_rendered_endpoints_px(axes)
    )
    paths = _build_rectangular_tip_paths_px(
        start_x_px=start_x_px,
        start_y_px=start_y_px,
        end_x_px=end_x_px,
        end_y_px=end_y_px,
        layout=mark.layout,
        bezier_fractions=mark.bezier_fractions,
    )

    mark.tip_indices = tip_indices
    mark.paths = paths

    group_xml = xml.SubElement(
        context.parent,
        "g",
        id=context.get_id(mark),
        attrib={"class": "toytree-Annotation-TipPaths"},
    )

    for idx, path in enumerate(paths):
        path_style = dict(mark.style)
        path_style["fill"] = "none"
        path_style.pop("opacity", None)
        if mark.colors is None:
            color = mark.stroke_color
        else:
            color = ToyColor(mark.colors[tip_indices[idx]])
        path_style["stroke"] = color
        if mark.opacity is not None:
            path_style.pop("stroke-opacity", None)
            path_style["stroke-opacity"] = float(mark.opacity[tip_indices[idx]])
        path_xml = xml.SubElement(
            group_xml,
            "path",
            id=f"TipPath-{idx}",
            d=path,
            style=concat_style_fix_color(path_style),
        )
        if mark.hover_labels is not None:
            xml.SubElement(path_xml, "title").text = str(
                mark.hover_labels[tip_indices[idx]]
            )


def render_tip_labels(
    axes: Cartesian,
    mark: AnnotationTipLabelMark,
    context: toyplot.html.RenderContext,
) -> None:
    """Render tip label annotation text with per-tip style and angle."""
    text_xml = xml.SubElement(
        context.parent,
        "g",
        id=context.get_id(mark),
        attrib={"class": "toytree-Annotation-TipLabels"},
    )

    xpx = axes.project("x", mark.ntable[:, 0])
    ypx = axes.project("y", mark.ntable[:, 1])
    for idx in range(mark.ntable.shape[0]):
        tstyle = dict(mark.styles[idx])
        if mark.colors is not None:
            tstyle["fill"] = ToyColor(mark.colors[idx])
        tstyle["opacity"] = float(mark.opacity[idx])
        render_text(
            root=text_xml,
            text=str(mark.labels[idx]),
            xpos=float(xpx[idx]),
            ypos=float(ypx[idx]),
            angle=float(mark.angles[idx]),
            attributes={"class": "toytree-Annotation-TipLabel"},
            style=tstyle,
        )
