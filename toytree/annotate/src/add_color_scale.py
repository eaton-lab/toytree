"""Continuous color scales on an existing tree Cartesian."""

import numpy as np
import toyplot.color
import toyplot.locator
import toyplot.text

from toytree.annotate.src._shared.checks import get_last_toytree_mark_for_tree
from toytree.core.apis import AnnotationAPI, add_subpackage_method
from toytree.data._src.map_colors import _map_color_values, _resolve_map
from toytree.drawing.src.marks.mark_annotation_key import AnnotationColorScaleMark

from ._shared.keys import TEXT_STYLE, add_key, css, finite, resolve_side, source_mapping


@add_subpackage_method(AnnotationAPI)
def add_color_scale(
    tree,
    axes,
    domain_min,
    domain_max,
    *,
    colormap="Spectral",
    side="span",
    position=None,
    offset=(0, 0),
    gap=15,
    orientation="auto",
    length=None,
    thickness=12,
    limits=None,
    ticks=None,
    tick_labels=None,
    tick_length=5,
    tick_style=None,
    tick_label_style=None,
    label=None,
    label_style=None,
    style=None,
):
    """Add a continuous color scale inside an existing Cartesian.

    Parameters
    ----------
    tree : ToyTree
        Tree associated with the drawing on axes. Supplied automatically
        when called through tree.annotate.
    axes : toyplot.coordinates.Cartesian
        Existing axes containing a drawing of this tree; no Numberline is created.
        If this tree has several drawings here, the latest supplies placement.
    domain_min, domain_max : float
        Finite, strictly increasing endpoints of the ORIGINAL color mapping,
        in trait units. They explicitly set the domain of a copied colormap.
    colormap : str or toyplot.color.Map, default="Spectral"
        Continuous Toyplot colormap (default Spectral). Categorical maps and
        palettes require a legend. The supplied object is never modified.
    side : str, default="span"
        Select the dimension ALONG which the colorbar stretches. ``span``
        / ``span+`` runs from first to last tip, on the tip-facing side;
        ``span-`` uses the opposite (root-facing) side. ``height`` /
        ``height+`` runs from root to farthest tip, above right/left trees
        or to the right of up/down trees; ``height-`` uses the opposite side.
        Screen sides left/right/top/bottom also work, using the tree extent
        along that side, and are required for circular / unrooted trees.
    position : (float, float) or None, default=None
        Explicit Cartesian (x, y) position in DATA units for the center of
        the colored rectangle. Overrides tree-relative centering and gap.
        With automatic length, the selected data span is centered here.
    offset : (float, float), default=(0, 0)
        Additional (x, y) displacement in PX units, positive right and down
        respectively. Moves the colorbar from its centered default position
        without changing its length. This argument does not take data units.
    gap : float, default=15
        Nonnegative pixel clearance beyond existing tree / annotation
        extents. Separate keys are not automatically arranged.
    orientation : {"auto", "horizontal", "vertical"}, default="auto"
        Auto follows the selected side: horizontal at top/bottom, vertical
        at left/right. Increasing values run left-to-right or bottom-to-top.
    length : float or None, default=None
        Length of the colored rectangle. None (default) stretches to the
        selected tree dimension in the FINAL drawing: first-to-last tip for
        span, root-to-farthest-tip for height. This remains aligned when
        additional annotations refit the Cartesian. A positive float overrides
        this with a fixed length in PX units, centered on the selected side.
        With an explicit orientation, the tree extent along that orientation
        supplies the automatic length.
    thickness : float, default=12
        Positive thickness of the colored rectangle in PX units, perpendicular
        to its length. This stays fixed when the Cartesian is refitted.
    limits : (float, float) or None, default=None
        Optional increasing displayed subinterval in TRAIT units (the source
        color-mapped quantity), not tree-coordinate or pixel units.
        Truncation retains the ORIGINAL value-to-color mapping, so its end
        colors need not be the colormap's extreme colors.
    ticks : sequence of float, toyplot.locator.TickLocator, or None
        Locations in TRAIT units, not pixels or tree coordinates. None uses
        five evenly spaced values including both endpoints. Explicit locations
        must be finite, distinct, and inside limits. Locator ticks outside
        limits are omitted. Use an empty sequence to omit ticks and tick text.
    tick_labels : sequence of str or None, default=None
        One label per displayed tick; default numeric or locator labels.
    tick_length : float, default=5
        Nonnegative tick length in pixels. Ticks extend below horizontal
        scales and rightward from vertical scales.
    tick_style : mapping or None, default=None
        Tick CSS style, default #262626 stroke with width 1px. Stroke widths
        are numeric PX values; underscore keys are also accepted.
    tick_label_style : mapping or None, default=None
        Tick text CSS style, default 12px Helvetica and #292724. Labels sit
        5px beyond tick endpoints: below horizontal scales using
        ``baseline_shift=-5``, or right of vertical scales using
        ``anchor_shift=5`` (CSS ``-toyplot-anchor-shift``). Override these
        style values to adjust the gap in PX units. Font sizes accept Toyplot
        units such as "14px"; underscore keys also work.
    label : str or None, default=None
        Optional title centered above the color rectangle. Vertical scales
        also use a horizontal title, avoiding rotated prose. None (default)
        means no label; the source feature name is not inserted automatically.
    label_style : mapping or None, default=None
        Title CSS style, default bold 12px Helvetica.
    style : mapping or None, default=None
        Rectangle border CSS style; defaults to a 0.75px #262626 stroke. Fill is
        supplied by the colormap, sampled at 256 evenly spaced values and
        rendered as an SVG gradient. Export through toytree.save uses the
        existing gradient-aware renderer selection.

    Returns
    -------
    AnnotationColorScaleMark
        Mark added to axes, with colormap, domain_min, domain_max, limits,
        tick locations, orientation, and length (None for automatic fitting).
        Pixel decorations and data anchors contribute to fitting. No new
        Canvas or Cartesian is returned; the source mapping is not modified.

    Raises
    ------
    ValueError
        If the color domain is not finite and increasing, limits fall outside
        it, ticks / tick labels are invalid, placement is invalid, or pixel
        dimensions are invalid. Automatic length also rejects a tree dimension
        with zero extent; supply a positive pixel length in that case.
    TypeError
        If a style is not a mapping or an option has an incompatible type.
    ToytreeError
        If axes do not contain this tree or the colormap is not recognized.

    Notes
    -----
    Automatic domain fitting reserves room on the existing
    canvas; Canvas width/height are not changed. Fixed domains or a canvas
    smaller than the key can clip it. No label collision avoidance is done.
    Constant or all-missing source traits need an explicit, meaningful
    domain supplied to this method rather than an inferred scale. Scales reject
    bounds whose conversion to floating-point coordinates loses information;
    rescale such features before drawing a quantitative key. Sampling and tick
    placement avoid overflowing finite domain spans.

    An explicit scale cannot check that another mark uses the same mapping.
    Match domain endpoints and colormap between them. A scale explains colors;
    it does not provide a branch-length axis or measurement-uncertainty model.

    See Also
    --------
    add_color_scale_from_annotation_marker : Reuse a saved annotation mapping.
    add_legend : Explain discrete categories or symbols.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.rtree.unittree(8, seed=123)
    >>> canvas, axes, _ = tree.draw(width=650, height=400)
    >>> scale = tree.annotate.add_color_scale(
    ...     axes, 0, 10, colormap="BlueRed", side="height", label="Trait value",
    ... )
    >>> # Crop the displayed range but retain the original 0-to-10 mapping.
    >>> cropped = tree.annotate.add_color_scale(
    ...     axes, 0, 10, colormap="BlueRed", limits=(2, 8),
    ...     side="span", length=180, offset=(15, 0), ticks=[2, 5, 8],
    ... )
    """
    # Validate the original mapping independently of the interval displayed
    # by this scale. Cropping must never renormalize the source colors.
    from toytree.data._src._color_map import normalize, sample_domain

    # Check endpoint representability before conversion can collapse large integers.
    from toytree.utils import ToytreeError

    try:
        sample_domain(domain_min, domain_max, 2)
    except ToytreeError as exc:
        raise ValueError(str(exc)) from exc
    low = finite(domain_min, "domain_min")
    high = finite(domain_max, "domain_max")
    if low >= high:
        raise ValueError(
            "domain_min must be smaller than domain_max; "
            "supply an explicit meaningful domain for constant traits."
        )
    # Work on a copy so assigning a domain cannot alter another annotation.
    cmap = _resolve_map(colormap)
    if isinstance(cmap, (toyplot.color.CategoricalMap, toyplot.color.Palette)):
        raise ValueError(
            "A color scale requires a continuous colormap; use add_legend()."
        )
    if isinstance(cmap, toyplot.color.Map):
        cmap.domain.min, cmap.domain.max = low, high
    metadata = {}
    _map_color_values([low, high], cmap, low, high, metadata=metadata)
    if metadata["categorical"]:
        raise ValueError(
            "A color scale requires a continuous colormap; use add_legend()."
        )
    cmap = metadata["colormap"]
    visible = np.asarray((low, high) if limits is None else limits, dtype=float)
    if (
        visible.shape != (2,)
        or not np.isfinite(visible).all()
        or not low <= visible[0] < visible[1] <= high
    ):
        raise ValueError(
            "limits must be an increasing subinterval of the original domain."
        )
    # Auto length is represented by data endpoints, not by a pixel width
    # measured now: adding this key will itself change the axes projection.
    length = None if length is None else finite(length, "length", positive=True)
    thickness = finite(thickness, "thickness", positive=True)
    tick_length = finite(tick_length, "tick_length", nonnegative=True)
    tmark = get_last_toytree_mark_for_tree(axes, tree)
    # Legends and scales share one convention: the side is named for the
    # tree dimension running along it, rather than its outward normal.
    resolved = resolve_side(tmark, side)
    if orientation not in ("auto", "horizontal", "vertical"):
        raise ValueError("orientation must be auto, horizontal, or vertical.")
    vertical = orientation == "vertical" or (
        orientation == "auto" and resolved in ("left", "right")
    )
    # Tip span excludes root position; tree height includes the root and the
    # most distant tip. Screen sides on circular trees use their drawn domain.
    scale_axis = "y" if vertical else "x"
    index = 1 if vertical else 0
    span_index = 1 if tmark.layout in ("r", "l") else 0
    if tmark.layout in ("r", "l", "u", "d") and index == span_index:
        data_domain = (tmark.ttable[:, index].min(), tmark.ttable[:, index].max())
    else:
        data_domain = tmark.domain(scale_axis)
    if length is None and data_domain[0] == data_domain[1]:
        raise ValueError(
            "The selected tree dimension has zero extent; set length in px."
        )

    # Tick positions are trait values, distinct from tree coordinates or px.
    auto_labels = None
    if ticks is None:
        locations = np.unique(sample_domain(*visible, 5))
    elif isinstance(ticks, toyplot.locator.TickLocator):
        locations, auto_labels, _ = ticks.ticks(*visible)
        locations = np.asarray(locations, dtype=float)
        inside = (locations >= visible[0]) & (locations <= visible[1])
        locations, auto_labels = locations[inside], np.asarray(auto_labels)[inside]
    else:
        locations = np.asarray(ticks, dtype=float)
    if (
        locations.ndim != 1
        or not np.isfinite(locations).all()
        or np.any((locations < visible[0]) | (locations > visible[1]))
    ):
        raise ValueError("ticks must be finite locations inside limits.")
    if len(np.unique(locations)) != len(locations):
        raise ValueError("ticks must not contain duplicate locations.")
    labels = (
        [f"{i:.4g}" for i in locations] if auto_labels is None else list(auto_labels)
    )
    if auto_labels is None and len(set(labels)) != len(labels):
        # Nearby distinct coordinates must not display identical rounded labels.
        labels = [repr(float(i)) for i in locations]
    if tick_labels is not None:
        labels = list(tick_labels)
        if len(labels) != len(locations):
            raise ValueError("tick_labels must have one label per displayed tick.")
    border = css(style, {"stroke": "#262626", "stroke-width": 0.75})
    tick_css = css(tick_style, {"stroke": "#262626", "stroke-width": 1})
    text_css = css(
        tick_label_style,
        {
            **TEXT_STYLE,
            "text-anchor": "start" if vertical else "middle",
            "alignment-baseline": "middle" if vertical else "hanging",
            "-toyplot-vertical-align": "middle" if vertical else "top",
            # Labels are anchored at tick endpoints. Keep their outward gap
            # in the text style so callers can override it in pixel units.
            # Toyplot's positive baseline shift moves up; negative moves down.
            "-toyplot-anchor-shift": 5 if vertical else 0,
            "baseline-shift": 0 if vertical else -5,
        },
    )
    title_css = css(
        label_style, {**TEXT_STYLE, "font-weight": "bold", "text-anchor": "middle"}
    )
    # Automatic scales initially have zero length in pixel geometry. Their
    # separate fractions place endpoints, ticks, and labels in data space;
    # the renderer combines those anchors with pixel thickness and padding.
    pixel_length = 0 if length is None else length
    width, height = (thickness, pixel_length) if vertical else (pixel_length, thickness)
    colors = cmap.sample_colors(*visible, 256)
    primitives = [("gradient", (0, 0, width, height), border, colors, vertical)]
    fractions = [(0, 1)]
    for value, text in zip(locations, labels):
        fraction = normalize([value], *visible)[0]
        if vertical:
            y = pixel_length * (1 - fraction)
            line = (width, y, width + tick_length, y)
            xytext = (width + tick_length, y, str(text))
        else:
            x = pixel_length * fraction
            line = (x, height, x, height + tick_length)
            xytext = (x, height + tick_length, str(text))
        primitives.extend(
            [("line", line, dict(tick_css)), ("text", xytext, dict(text_css))]
        )
        # Fraction zero is the left end horizontally and the top vertically.
        screen_fraction = 1 - fraction if vertical else fraction
        fractions.extend([(screen_fraction, screen_fraction), (screen_fraction,)])
    if label is not None:
        # Clear topmost endpoint labels as well as the color rectangle.
        from toytree.drawing.src.marks.mark_annotation_key import primitive_bounds

        bounds = primitive_bounds(primitives)
        ext = toyplot.text.extents([str(label)], [0], title_css)
        primitives.append(
            ("text", (width / 2, bounds[2] - 8 - ext[3][0], str(label)), title_css)
        )
        fractions.append((0 if vertical else 0.5,))
    mark = add_key(
        tree,
        axes,
        primitives,
        side=resolved,
        position=position,
        offset=offset,
        gap=gap,
        kind="ColorScale",
        mark_type=AnnotationColorScaleMark,
        mark_options={
            "scale_axis": scale_axis,
            "data_domain": data_domain,
            "fractions": fractions,
            "length": length,
            "offset": offset,
            "explicit_position": position is not None,
        },
    )
    mark.colormap = cmap
    mark.domain_min, mark.domain_max = low, high
    mark.limits = tuple(visible)
    mark.ticks = locations.copy()
    mark.orientation = "vertical" if vertical else "horizontal"
    return mark


@add_subpackage_method(AnnotationAPI)
def add_color_scale_from_annotation_marker(
    tree,
    axes,
    mark,
    *,
    side="span",
    position=None,
    offset=(0, 0),
    gap=15,
    orientation="auto",
    length=None,
    thickness=12,
    limits=None,
    ticks=None,
    tick_labels=None,
    tick_length=5,
    tick_style=None,
    tick_label_style=None,
    label=None,
    label_style=None,
    style=None,
):
    """Add a continuous color scale from a feature-mapped tip annotation.

    Parameters
    ----------
    tree : ToyTree
        Tree associated with the drawing on axes. Supplied automatically
        when called through tree.annotate.
    axes : toyplot.coordinates.Cartesian
        Existing axes containing a drawing of this tree; no Numberline is created.
        If this tree has several drawings here, the latest supplies placement.
    mark : annotation Mark
        A feature-mapped node marker or tip tile, bar, path, marker, or text
        mark on these axes. Its saved colormap and original data domain supply
        the scale; subsequent tree-value changes do not change that snapshot.
        Masked observations remain part of the original domain. Missing values
        have no numeric scale entry. For categories, use a legend instead.
    side : str, default="span"
        Select the dimension ALONG which the colorbar stretches. ``span``
        / ``span+`` runs from first to last tip, on the tip-facing side;
        ``span-`` uses the opposite (root-facing) side. ``height`` /
        ``height+`` runs from root to farthest tip, above right/left trees
        or to the right of up/down trees; ``height-`` uses the opposite side.
        Screen sides left/right/top/bottom also work, using the tree extent
        along that side, and are required for circular / unrooted trees.
    position : (float, float) or None, default=None
        Explicit Cartesian (x, y) position in DATA units for the center of
        the colored rectangle. Overrides tree-relative centering and gap.
        With automatic length, the selected data span is centered here.
    offset : (float, float), default=(0, 0)
        Additional (x, y) displacement in PX units, positive right and down
        respectively. Moves the colorbar from its centered default position
        without changing its length. This argument does not take data units.
    gap : float, default=15
        Nonnegative pixel clearance beyond existing tree / annotation
        extents. Separate keys are not automatically arranged.
    orientation : {"auto", "horizontal", "vertical"}, default="auto"
        Auto follows the selected side: horizontal at top/bottom, vertical
        at left/right. Increasing values run left-to-right or bottom-to-top.
    length : float or None, default=None
        Length of the colored rectangle. None (default) stretches to the
        selected tree dimension in the FINAL drawing: first-to-last tip for
        span, root-to-farthest-tip for height. This remains aligned when
        additional annotations refit the Cartesian. A positive float overrides
        this with a fixed length in PX units, centered on the selected side.
        With an explicit orientation, the tree extent along that orientation
        supplies the automatic length.
    thickness : float, default=12
        Positive thickness of the colored rectangle in PX units, perpendicular
        to its length. This stays fixed when the Cartesian is refitted.
    limits : (float, float) or None, default=None
        Optional increasing displayed subinterval in TRAIT units (the source
        color-mapped quantity), not tree-coordinate or pixel units.
        Truncation retains the ORIGINAL value-to-color mapping, so its end
        colors need not be the colormap's extreme colors.
    ticks : sequence of float, toyplot.locator.TickLocator, or None
        Locations in TRAIT units, not pixels or tree coordinates. None uses
        five evenly spaced values including both endpoints. Explicit locations
        must be finite, distinct, and inside limits. Locator ticks outside
        limits are omitted. Use an empty sequence to omit ticks and tick text.
    tick_labels : sequence of str or None, default=None
        One label per displayed tick; default numeric or locator labels.
    tick_length : float, default=5
        Nonnegative tick length in pixels. Ticks extend below horizontal
        scales and rightward from vertical scales.
    tick_style : mapping or None, default=None
        Tick CSS style, default #262626 stroke with width 1px. Stroke widths
        are numeric PX values; underscore keys are also accepted.
    tick_label_style : mapping or None, default=None
        Tick text CSS style, default 12px Helvetica and #292724. Labels sit
        5px beyond tick endpoints: below horizontal scales using
        ``baseline_shift=-5``, or right of vertical scales using
        ``anchor_shift=5`` (CSS ``-toyplot-anchor-shift``). Override these
        style values to adjust the gap in PX units. Font sizes accept Toyplot
        units such as "14px"; underscore keys also work.
    label : str or None, default=None
        Optional title centered above the color rectangle. Vertical scales
        also use a horizontal title, avoiding rotated prose. None (default)
        means no label; the source feature name is not inserted automatically.
    label_style : mapping or None, default=None
        Title CSS style, default bold 12px Helvetica.
    style : mapping or None, default=None
        Rectangle border CSS style; defaults to a 0.75px #262626 stroke. Fill is
        supplied by the colormap, sampled at 256 evenly spaced values and
        rendered as an SVG gradient. Export through toytree.save uses the
        existing gradient-aware renderer selection.

    Returns
    -------
    AnnotationColorScaleMark
        Mark added to axes, with colormap, domain_min, domain_max, limits,
        tick locations, orientation, and length (None for automatic fitting).
        Pixel decorations and data anchors contribute to fitting. No new
        Canvas or Cartesian is returned; the source mapping is not modified.

    Raises
    ------
    ValueError
        If the color domain is not finite and increasing, limits fall outside
        it, ticks / tick labels are invalid, placement is invalid, or pixel
        dimensions are invalid. Also raised for source marks on other axes or
        trees, missing mapping metadata, or categorical / constant / all-missing
        mappings without a usable continuous domain. Automatic length also
        rejects a tree dimension with zero extent; supply a positive pixel
        length in that case.
    TypeError
        If a style is not a mapping or an option has an incompatible type.
    ToytreeError
        If axes do not contain this tree or the colormap is not recognized.

    Notes
    -----
    Automatic domain fitting reserves room on the existing
    canvas; Canvas width/height are not changed. Fixed domains or a canvas
    smaller than the key can clip it. No label collision avoidance is done.
    Constant or all-missing source traits need an explicit, meaningful
    domain supplied to this method rather than an inferred scale. Scales reject
    bounds whose conversion to floating-point coordinates loses information;
    rescale such features before drawing a quantitative key. Sampling and tick
    placement avoid overflowing finite domain spans.

    This helper retrieves saved colors and domain, not mapped marker size,
    shape, or opacity. To update the scale after recoloring a trait, create a
    new source annotation and scale. Use add_color_scale to set an independent
    domain explicitly. Numeric labels describe trait values, not branch lengths.

    See Also
    --------
    add_color_scale : Specify a continuous colormap and domain explicitly.
    add_legend_from_annotation_marker : Explain categorical source colors.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.rtree.unittree(8, seed=123)
    >>> _ = tree.pcm.simulate_continuous_trait(name="X", seed=321, inplace=True)
    >>> canvas, axes, _ = tree.draw(width=650, height=400)
    >>> tiles = tree.annotate.add_tip_tiles(axes, color=("X", "BlueRed"))
    >>> scale = tree.annotate.add_color_scale_from_annotation_marker(
    ...     axes, tiles, side="span", label="Trait X",
    ... )
    >>> # A second scale uses fixed pixel length and no title.
    >>> other = tree.annotate.add_color_scale_from_annotation_marker(
    ...     axes, tiles, side="height", length=180, offset=(0, -10), label=None,
    ... )
    """
    # Read the saved mapping, not current tree data or sampled marker colors.
    metadata = source_mapping(tree, axes, mark)
    if metadata["categorical"]:
        raise ValueError(
            "Categorical color mapping: use add_legend_from_annotation_marker()."
        )
    cmap = metadata["colormap"]
    if cmap.domain.min is None or cmap.domain.max is None:
        raise ValueError(
            "The source has no finite domain. Use add_color_scale with an "
            "explicit meaningful domain for an all-missing trait."
        )
    # Forward layout / style choices unchanged. In particular, label=None
    # intentionally leaves the scale unlabeled rather than naming the feature.
    return add_color_scale(
        tree,
        axes,
        cmap.domain.min,
        cmap.domain.max,
        colormap=cmap,
        side=side,
        position=position,
        offset=offset,
        gap=gap,
        orientation=orientation,
        length=length,
        thickness=thickness,
        limits=limits,
        ticks=ticks,
        tick_labels=tick_labels,
        tick_length=tick_length,
        tick_style=tick_style,
        tick_label_style=tick_label_style,
        label=label,
        label_style=label_style,
        style=style,
    )
