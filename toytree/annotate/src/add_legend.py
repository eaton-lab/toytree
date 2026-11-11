"""Legends made of markers and text on an existing Cartesian."""

import re
from collections.abc import Mapping
from copy import deepcopy

import numpy as np
import toyplot.text

from toytree.color import ToyColor
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.drawing.src.marks.mark_pie import PieChartMark

from ._shared.keys import TEXT_STYLE, add_key, css, finite, source_mapping


@add_subpackage_method(AnnotationAPI)
def add_legend(
    tree,
    axes,
    entries,
    *,
    side="height",
    position=None,
    offset=(0, 0),
    gap=15,
    marker="s",
    size=10,
    spacing=8,
    label=None,
    marker_style=None,
    label_style=None,
    title_style=None,
):
    """Add a single-column legend to an existing tree Cartesian.

    Use a legend to explain discrete color or symbol encodings. Entries are
    placed in the supplied order; this method does not infer categories or
    frequencies from the tree. The returned mark participates in Cartesian
    extent fitting, including its symbols, entry text, and optional title.

    Parameters
    ----------
    tree : ToyTree
        Tree associated with a drawing on ``axes``. Supplied automatically
        when called as ``tree.annotate.add_legend(...)``.
    axes : toyplot.coordinates.Cartesian
        Existing axes containing this tree. No additional axes are created.
        When this tree has several drawings on the axes, the latest is used.
    entries : mapping or sequence of (label, color) pairs
        Nonempty entries in display order, for example
        ``{"forest": "green", "desert": "tan"}``. A sequence permits repeated
        display labels. Colors accept Toyplot color syntax. Labels are
        converted to strings and support Toyplot's text markup. There is no
        automatic missing-data filtering; supply any missing-data key yourself.
    side : str, default="height"
        Tree dimension along the selected side. ``"span"`` / ``"span+"``
        places the legend on the tip-facing side, centered between the first
        and last tip; ``"span-"`` uses the root-facing side. ``"height"`` /
        ``"height+"`` centers it along root-to-tip height, above right/left
        trees or to the right of up/down trees; ``"height-"`` uses the opposite
        side. Screen sides ``"left"``, ``"right"``, ``"top"``, and ``"bottom"``
        work for all layouts and are required for circular / unrooted trees.
        Side controls placement: the legend remains a single column and does
        not rotate or stretch to the tree dimension.
    position : (float, float) or None, default=None
        Cartesian (x, y) coordinates in DATA units for the center of the
        complete legend, including its title. Overrides automatic side
        placement and gap. Side is still validated.
    offset : (float, float), default=(0, 0)
        Additional (x, y) displacement in PX units, positive right and down.
        Applied after side placement or an explicit data position. Does not
        change symbol size, font size, or spacing.
    gap : float, default=15
        Nonnegative clearance in PX units beyond the existing tree and
        annotation extents on the chosen side. Ignored when position is set.
        Independently added legends / scales do not avoid one another.
    marker : str or sequence of str, default="s"
        One repeated Toyplot symbol shape or one shape per entry, e.g.
        ``"s"``, ``"o"``, ``"^"``, ``"-"``, or ``"r2x1"``. Rectangle shape
        multipliers scale the nominal size in each dimension.
    size : float, default=10
        Positive nominal symbol size in PX units, shared by all entries.
    spacing : float, default=8
        Nonnegative spacing in PX units between rows, between symbols and
        entry text, and between the optional title and the entries.
    label : str or None, default=None
        Optional title centered above the entries. None omits the title.
    marker_style : mapping or None, default=None
        Symbol CSS style; underscore keys are also accepted. Entry colors
        override fill. Filled shapes default to stroke="none", while line-only
        shapes default to the entry color. The default stroke width is 1px,
        so specifying stroke="black" alone produces a visible outline. Widths
        are numeric PX values; an explicit stroke_width=0 disables the stroke.
    label_style : mapping or None, default=None
        Entry text CSS style, default 12px Helvetica, #292724, left anchored
        and vertically centered in each row. Font sizes accept Toyplot units
        such as ``"14px"``. Underscore keys are also accepted.
    title_style : mapping or None, default=None
        Title CSS style, inherited from label_style with bold weight and a
        centered text anchor. Explicit settings override these defaults.

    Returns
    -------
    AnnotationKeyMark
        Mark added to axes, containing pixel primitives and their measured
        bounds at a data-coordinate anchor. Text and symbols contribute to
        fitting; no new Canvas or Cartesian is returned.

    Raises
    ------
    ValueError
        If entries are empty or malformed, shape counts do not match entries,
        a shape is unsupported, sizes are invalid, or placement is invalid.
    TypeError
        If a style is not a mapping or entries / shapes cannot be iterated.
    ToytreeError
        If axes do not contain an appropriate drawing of this tree.
    ToyColorError
        If an entry color is not recognized.

    Notes
    -----
    Automatic fitting reserves room within the existing
    Canvas dimensions. Fixed axes domains or a canvas smaller than the legend
    can still clip content. Labels do not wrap, and multiple legends are not
    arranged automatically. Use a larger drawing or adjust side / offset as
    needed. Pixel spacing is independent of branch-length units.

    See Also
    --------
    add_legend_from_annotation_marker : Retrieve categories and colors from a mark.
    add_color_scale : Explain a continuous color mapping.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.rtree.unittree(8, seed=123)
    >>> canvas, axes, _ = tree.draw(width=650, height=400)
    >>> legend = tree.annotate.add_legend(
    ...     axes, {"forest": "green", "desert": "tan"},
    ...     side="span", marker="s", label="Habitat",
    ... )
    >>> # Explicit data position, followed by a pixel adjustment.
    >>> other = tree.annotate.add_legend(
    ...     axes, [("sampled", "black")], marker="o",
    ...     position=(-0.5, -1), offset=(0, 12),
    ... )
    """
    # Normalize entries once, preserving the caller's order and color choices.
    pairs = list(entries.items()) if isinstance(entries, Mapping) else list(entries)
    if not pairs or any(not isinstance(i, (tuple, list)) or len(i) != 2 for i in pairs):
        raise ValueError("entries must contain one or more (label, color) pairs.")
    shapes = [marker] * len(pairs) if isinstance(marker, str) else list(marker)
    if len(shapes) != len(pairs):
        raise ValueError("marker must be one shape or one shape per entry.")
    allowed = {
        "o",
        "s",
        "d",
        "^",
        "v",
        "<",
        ">",
        "+",
        "x",
        "*",
        "|",
        "-",
        "/",
        "\\",
        "oo",
        "o|",
        "o-",
        "o/",
        "o\\",
        "o+",
        "ox",
        "o*",
    }
    for shape in shapes:
        if not isinstance(shape, str) or (
            shape not in allowed
            and not re.fullmatch(r"r[0-9]+(?:\.[0-9]+)?x[0-9]+(?:\.[0-9]+)?", shape)
        ):
            raise ValueError(f"Unsupported marker shape: {shape!r}.")
        if shape.startswith("r") and min(map(float, shape[1:].split("x"))) <= 0:
            raise ValueError("Rectangular marker dimensions must be positive.")
    size = finite(size, "size", positive=True)
    spacing = finite(spacing, "spacing", nonnegative=True)
    text_style = css(
        label_style,
        {**TEXT_STYLE, "text-anchor": "start", "alignment-baseline": "middle"},
    )
    title_style = css(
        title_style, {**text_style, "font-weight": "bold", "text-anchor": "middle"}
    )
    # A stroke color alone must produce an outline. Keep a usable width in
    # the defaults; stroke="none" still suppresses outlines on filled symbols.
    # An explicit zero width remains a valid way to turn an outline off.
    symbol_style = css(marker_style, {"stroke": "none", "stroke-width": 1})
    # Reserve enough room for the actual symbol footprint and text in each row.
    widths, heights = [], []
    for shape in shapes:
        width = height = size * (np.sqrt(2) if shape == "d" else 1)
        if shape.startswith("r"):
            width, height = [size * float(i) for i in shape[1:].split("x")]
        widths.append(width)
        heights.append(height)
    symbol_x = max(widths) / 2
    text_x = max(widths) + spacing
    primitives = []
    y = 0.0
    for (name, color), shape, height in zip(pairs, shapes, heights):
        name = str(name)
        entry_style = {**symbol_style, "fill": ToyColor(color)}
        if shape in {"|", "-", "+", "x", "*", "/", "\\"}:
            if marker_style is None or "stroke" not in marker_style:
                entry_style["stroke"] = ToyColor(color)
        ext = toyplot.text.extents([name], [0], text_style)
        row_height = max(
            height + 2 * symbol_style["stroke-width"], ext[3][0] - ext[2][0]
        )
        y += row_height / 2
        primitives.append(
            (
                "symbol",
                (symbol_x, y, size, shape),
                entry_style,
            )
        )
        primitives.append(("text", (text_x, y, name), dict(text_style)))
        y += row_height / 2 + spacing
    if label is not None:
        from toytree.drawing.src.marks.mark_annotation_key import primitive_bounds

        bounds = primitive_bounds(primitives)
        title_ext = toyplot.text.extents([str(label)], [0], title_style)
        title_y = bounds[2] - spacing - title_ext[3][0]
        primitives.append(
            ("text", ((bounds[0] + bounds[1]) / 2, title_y, str(label)), title_style)
        )
    return add_key(
        tree,
        axes,
        primitives,
        side=side,
        position=position,
        offset=offset,
        gap=gap,
        kind="Legend",
    )


@add_subpackage_method(AnnotationAPI)
def add_legend_from_annotation_marker(tree, axes, mark, *, labels=None, **kwargs):
    """Add a categorical color legend from an annotation's saved mapping.

    Categories and colors are copied from the mapping saved when the source
    annotation was created. This avoids assigning different colors to the
    same categories when a tree feature or colormap is subsequently changed.
    The legend describes color encodings, not category frequencies.

    Parameters
    ----------
    tree : ToyTree
        Tree associated with the source annotation and a drawing on axes.
        Supplied automatically by ``tree.annotate``.
    axes : toyplot.coordinates.Cartesian
        Existing axes containing both the tree drawing and the source mark.
        The latest drawing of this tree supplies placement coordinates.
    mark : annotation Mark
        Feature-mapped edge overlays, node markers, or tip tiles, bars, paths,
        markers, or
        text with a saved categorical color mapping. Includes categories hidden
        by a display mask; missing values are omitted. The original mapping's sorted
        declared state order is retained, including unused states. Otherwise strings
        sort lexically and numeric categories numerically; identities remain typed.
        Continuous mappings require a color scale. Plain arrays of preassigned
        colors do not contain enough information to infer category labels.
        Node pie markers are also supported: each pie-data column contributes
        a filled circle in its original color, including zero-weight categories.
        Pie categories keep column order and default to labels "0", "1", ...;
        use labels to supply state names. Wedges are not used as legend symbols.
    labels : sequence of str or None, default=None
        Optional replacement display labels, one per saved category in its
        original order. None uses the saved category names. This changes text
        only, without reordering or recoloring entries. For pie markers, supply
        labels in the order of the pie-data columns, not alphabetical order.
    **kwargs
        Optional placement and styling arguments listed below, forwarded to
        add_legend. Unknown keyword arguments raise TypeError.

    Other Parameters
    ----------------
    side : str, default="height"
        ``"span"`` / ``"span+"`` places the legend on the tip-facing side,
        centered across the tips; ``"span-"`` uses the root-facing side.
        ``"height"`` / ``"height+"`` centers it along root-to-tip height,
        above right/left trees or to the right of up/down trees; ``"height-"``
        selects the opposite side. Screen sides left/right/top/bottom are
        also accepted and are required for circular / unrooted trees.
        The legend remains a single column; side does not rotate or stretch it.
    position : (float, float) or None, default=None
        Cartesian (x, y) position in DATA units for the center of the complete
        legend, including its title. Overrides side placement and gap.
    offset : (float, float), default=(0, 0)
        Additional (x, y) displacement in PX units, positive right and down,
        applied after tree-relative placement or an explicit data position.
    gap : float, default=15
        Nonnegative clearance in PX units beyond existing tree / annotation
        extents. Ignored with position. Separate keys do not avoid one another.
    marker : str or sequence of str, optional
        One repeated Toyplot shape or one per category, such as ``"s"``,
        ``"o"``, ``"^"``, or ``"r2x1"``. Defaults to squares for tiles / bars,
        circles for other supported source marks. Shapes are not inferred
        from independently mapped source-marker shapes.
    size : float, default=10
        Positive nominal legend symbol size in PX units. Source marker sizes
        are not copied; rectangle shape multipliers affect this nominal size.
    spacing : float, default=8
        Nonnegative spacing in PX units between rows, symbols and entry text,
        and the title and entries.
    label : str or None, optional
        Title centered above the entries. If omitted, use the saved feature
        name. Explicit None omits the title; a string replaces it.
    marker_style : mapping or None, default=None
        Symbol CSS style, accepting underscore keys. Inherits the source's
        uniform stroke color, width, opacity, dash array, line cap, and line
        join. Explicit settings override inherited values without changing the
        source mark. Saved category colors override fill. If a new stroke color
        is supplied without a width and the source width was zero, use 1px.
        Explicit stroke_width=0 or stroke="none" disables the outline. Widths
        are numeric PX values. Pie markers inherit ostroke and ostroke_width;
        their internal wedge dividers are not copied. Per-node style mappings
        are not inferred.
    label_style : mapping or None, default=None
        Entry text CSS style, default 12px Helvetica, #292724, left anchored
        and vertically centered. Font sizes accept Toyplot units; underscore
        keys are accepted. Source text styling and opacity are not copied.
    title_style : mapping or None, default=None
        Title CSS style, inheriting label_style with bold weight and a
        centered anchor; explicit settings override these defaults.

    Returns
    -------
    AnnotationKeyMark
        Independent legend mark added to axes, with copied category colors,
        data-coordinate anchor, pixel primitives, and measured text / symbol
        extents. Creating it does not modify the source annotation.

    Raises
    ------
    ValueError
        If mark belongs to another tree or axes, lacks a categorical mapping,
        has no nonmissing categories, labels has the wrong length, or symbol
        sizes, shapes, or placement are invalid.
    TypeError
        If a style is not a mapping, a sequence is invalid, or an unknown
        keyword argument is supplied.
    ToytreeError
        If axes do not contain an appropriate drawing of this tree.

    Notes
    -----
    This helper explains color only: it does not infer keys
    for independently mapped size, shape, or opacity. Include a missing-data
    entry using add_legend when that distinction matters. Subsequent tree-data
    changes require a new source annotation and legend to update the mapping.

    Cartesian fitting includes the legend's text and symbols but does not
    change Canvas dimensions. Fixed axes domains or small canvases may clip
    content. Labels do not wrap; separate legends are not arranged automatically.

    See Also
    --------
    add_legend : Supply categories, order, and colors explicitly.
    add_color_scale_from_annotation_marker : Explain a continuous source mapping.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.rtree.unittree(8, seed=123)
    >>> tree = tree.set_node_data(
    ...     "habitat", {i: "forest" if i < 4 else "desert" for i in range(8)},
    ... )
    >>> canvas, axes, _ = tree.draw(width=650, height=400)
    >>> tiles = tree.annotate.add_tip_tiles(axes, color=("habitat", "Set2"))
    >>> legend = tree.annotate.add_legend_from_annotation_marker(
    ...     axes, tiles, side="span", label="Habitat",
    ... )
    >>> # Replacement labels follow sorted category order: desert, forest.
    >>> other = tree.annotate.add_legend_from_annotation_marker(
    ...     axes, tiles, side="height", labels=["Dry", "Wooded"], label=None,
    ... )
    """
    # Match each saved category to its original color, independent of masking
    # or subsequent changes to tree data. Only display labels may be replaced.
    metadata = source_mapping(tree, axes, mark)
    if not metadata["categorical"]:
        raise ValueError(
            "Continuous color mapping: use add_color_scale_from_annotation_marker()."
        )
    categories = metadata["categories"]
    names = list(categories) if labels is None else list(labels)
    if len(names) != len(categories):
        raise ValueError("labels must contain one label per mapped category.")
    strings = np.array([str(i) for i in metadata["values"]])
    entries = []
    for category_index, (name, category) in enumerate(zip(names, categories)):
        if metadata.get("category_colors") is not None:
            color = metadata["category_colors"][category_index]
        else:
            idx = np.flatnonzero((strings == category) & ~metadata["missing"])[0]
            color = metadata["colors"][idx]
        entries.append((name, color))
    # Copy the source's uniform outline style, then apply user overrides.
    # Category fills come from the saved mapping; source fonts and per-node
    # size / shape / opacity mappings do not belong in a categorical color key.
    source_style = getattr(mark, "style", {})
    if isinstance(mark, PieChartMark):
        # A pie's outer circle supplies the legend outline. Its wedge-divider
        # style and rotation have no meaning for a single filled state marker.
        source_style = {"stroke": mark.ostroke, "stroke-width": mark.ostroke_width}
    stroke_keys = {
        "stroke",
        "stroke-width",
        "stroke-opacity",
        "stroke-dasharray",
        "stroke-linecap",
        "stroke-linejoin",
    }
    inherited = deepcopy({k: v for k, v in source_style.items() if k in stroke_keys})
    overrides = css(kwargs.pop("marker_style", None), {})
    # Setting a new stroke color should also enable an outline if the source
    # deliberately had zero width. An explicit override of zero takes priority.
    if "stroke" in overrides and "stroke-width" not in overrides:
        if not inherited.get("stroke-width", 1):
            inherited["stroke-width"] = 1
    kwargs["marker_style"] = {**inherited, **overrides}
    kwargs.setdefault("marker", getattr(mark, "_legend_shape", "s"))
    kwargs.setdefault("label", metadata.get("feature"))
    return add_legend(tree, axes, entries, **kwargs)
