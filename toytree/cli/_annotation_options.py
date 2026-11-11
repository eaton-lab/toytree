"""Lightweight annotation help vocabulary shared by CLI help and schemas."""

SHORT_OPTIONS = {
    "colors": "-c",
    "bar_min": "-min",
    "bar_max": "-max",
    "z_index": "-z",
    "spans": "-sp",
    "ends": "-en",
    "bezier_fractions": "-bf",
    "offset_start": "-ost",
    "offset_end": "-oen",
    "rotate": "-r",
    "ostroke": "-oc",
    "ostroke_width": "-ow",
    "istroke": "-ic",
    "istroke_width": "-iw",
    "labels": "-l",
    "data": "-d",
    "color": "-c",
    "marker": "-m",
    "size": "-s",
    "width": "-w",
    "opacity": "-op",
    "style": "-S",
    "font_size": "-fs",
    "angle": "-a",
    "xshift": "-x",
    "yshift": "-y",
    "depth": "-D",
    "offset": "-of",
    "label": "-lb",
    "label_style": "-L",
    "offset_depth": "-od",
    "offset_span": "-os",
    "align": "-al",
    "side": "-sd",
    "position": "-p",
    "gap": "-g",
    "scale": "-sc",
}

PARAMETER_HELP = {
    "colors": "one CSS color per category, in component order; excludes --cmap",
    "bar_min": "required lower absolute node height: feature, number, or values",
    "bar_max": "required upper absolute node height: feature, number, or values",
    "z_index": "scenegraph insertion index; lower indices place bars behind marks",
    "spans": "endpoint span coordinates: tip feature or values in data units",
    "ends": "endpoint depth coordinates: tip feature or values; overrides --depth",
    "bezier_fractions": "two control fractions: 0 <= first < second <= 1",
    "offset_start": "path-start displacement along tree depth in pixels",
    "offset_end": "path-end displacement along tree depth in pixels",
    "rotate": "pie starting angle in degrees",
    "ostroke": "outer pie outline color",
    "ostroke_width": "outer pie outline width in pixels",
    "istroke": "wedge-divider color",
    "istroke_width": "wedge-divider width in pixels",
    "labels": "feature name or explicit labels in index order",
    "data": "numeric tip feature or values for bar lengths; default unit bars",
    "color": "CSS color or colors in index order; use --color-feature for mappings",
    "marker": "marker shape or shapes, e.g. o, s, ^, r2x1",
    "size": "marker size in pixels, numeric feature, or values",
    "width": "edge width in pixels, numeric feature, or values",
    "opacity": "opacity from 0 to 1, numeric feature, or values",
    "font_size": "text size in pixels",
    "angle": "text rotation in degrees, numeric feature, or values",
    "xshift": "horizontal displacement in pixels; positive moves right",
    "yshift": "vertical displacement in pixels; positive moves down",
    "italic": "use italic text; bare flag means true",
    "bold": "use bold text; bare flag means true",
    "font_family": "text font family, e.g. Helvetica",
    "font_weight": "text weight, e.g. normal, bold, or 700",
    "text_anchor": "text alignment: start, middle, or end",
    "offset_depth": "tip-text displacement along tree depth in pixels",
    "offset_span": "tip-text displacement along tip spacing in pixels",
    "align": "align with other tracks or rulers; bare flag means true",
    "depth": "track depth in pixels; must be positive",
    "offset": "distance from tips to the track in pixels",
    "below": "draw behind the tree; bare flag means true",
    "hover": "show bar values on hover; bare flag means true",
    "label": "track or scale title; quote text containing spaces",
    "label_angle": "track-title rotation in degrees",
    "label_gap": "gap between tiles and track title in pixels",
    "use_color_gradient": "interpolate edge colors; bare flag means true",
    "stroke_linecap": "line ends: butt, round, or square",
    "stroke_linejoin": "line joins: miter, round, or bevel",
    "stroke_dasharray": "dash pattern, e.g. '5,3', or none",
    "side": "span[+/-], height[+/-], left, right, top, or bottom",
    "position": "explicit center as x y in tree data units",
    "gap": "clearance beyond tree and annotations in pixels",
    "spacing": "legend row and text spacing in pixels",
    "orientation": "color-scale direction: auto, horizontal, or vertical",
    "length": "color-scale length in pixels; default follows tree extent",
    "thickness": "color-scale thickness in pixels; must be positive",
    "limits": "displayed minimum maximum in mapped feature units",
    "ticks": "tick locations in mapped feature units; '[]' hides ticks",
    "tick_labels": "one text label per displayed tick",
    "tick_length": "color-scale tick length in pixels",
    "show_spine": "show axis line; bare flag means true",
    "show_ticks": "show tick marks; bare flag means true",
    "show_tick_labels": "show tick text; bare flag means true",
    "label_center": "center title on the visible spine or the full axis: spine/axis",
    "label_offset": "axis-title displacement in pixels",
    "tick_locations": "explicit tick positions in axis data units",
    "ticks_near": "tick extent toward the drawing in pixels",
    "ticks_far": "tick extent away from the drawing in pixels",
    "tick_labels_offset": "gap between ticks and their labels in pixels",
    "padding": "minimum gap between drawing and ruler in pixels",
    "expand_margin": "extra pixel margin: one value or top right bottom left",
    "scale": "positive divisor for displayed tick values",
    "formatter": "tick-label format string, e.g. '{:.2f}'",
    "precision": "decimal precision for default tick formatting",
    "trim": "numeric trimming: k, ., 0, or -",
}

PLACEMENT = {
    "offset_start",
    "offset_end",
    "spans",
    "ends",
    "bezier_fractions",
    "z_index",
    "xshift",
    "yshift",
    "offset",
    "offset_depth",
    "offset_span",
    "depth",
    "align",
    "below",
    "side",
    "position",
    "gap",
    "spacing",
    "orientation",
    "length",
    "thickness",
    "padding",
    "expand_margin",
}


def parameter_help(method, key, field):
    """Describe accepted values and units, retaining meaningful defaults."""
    if field["kind"] == "style":
        text = key in {
            "label_style",
            "title_style",
            "tick_label_style",
            "tick_labels_style",
        } or (key == "style" and method in {"node-labels", "edge-labels", "tip-text"})
        example = "font-size=12 fill=black" if text else "stroke=black stroke-width=1"
        return f"{key.replace('_', ' ')} CSS properties, e.g. {example}"
    description = PARAMETER_HELP[key]
    if method in {"node-pies", "edge-pies"} and key == "data":
        description = (
            "required probability feature or JSON array; scalar rows mean (p, 1-p)"
        )
    elif method == "node-bars" and key == "size":
        description = "bar thickness in tree-spacing units, feature, or values"
    elif method == "tip-paths" and key == "hover":
        description = "hover labels: true/false, tip feature, or text values"
    elif method == "tip-paths" and key == "offset_span":
        description = "shift both endpoints along tip spacing in pixels"
    elif method == "tip-paths" and key == "depth":
        description = "positive fallback path depth in pixels; ignored with --ends"
    elif method == "edges" and key in {"xshift", "yshift"}:
        description = (
            "horizontal displacement in data units"
            if key == "xshift"
            else "vertical displacement in data units"
        )
    elif method == "legend" and key == "labels":
        description = "replacement category labels in source order"
    elif method == "legend" and key == "size":
        description = "positive legend marker size in pixels"
    elif method == "tip-bars" and key == "width":
        description = "bar thickness as a fraction of each tip slot, >0 and <=1"
    elif method in {"legend", "color-scale"} and key == "offset":
        description = "x y displacement in pixels; positive moves right and down"
    if field.get("inherited"):
        return description + " [source default]"
    default = field.get("default")
    if default is not None and key not in {"color", "data"}:
        description += (
            f" [{str(default).lower() if isinstance(default, bool) else default}]"
        )
    return description
