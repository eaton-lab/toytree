"""Explicit CLI annotation registry. Keep defaults aligned with public APIs.

This module must remain independent of plotting imports.
"""

from ._annotation_descriptions import METHOD_DETAILS, METHOD_HELP

ANNOTATIONS = {
    "node-labels": {
        "function": "add_node_labels",
        "parameters": {
            "labels": {"kind": "value", "default": "idx"},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": 1.0},
            "font_size": {"kind": "number", "default": 12},
            "angle": {"kind": "value", "default": 0},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
            "style": {"kind": "style", "default": None},
        },
        "selection": True,
        "source": False,
    },
    "edge-labels": {
        "function": "add_edge_labels",
        "parameters": {
            "labels": {"kind": "value", "default": "idx"},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": 1.0},
            "font_size": {"kind": "number", "default": 12},
            "angle": {"kind": "value", "default": 0},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
            "style": {"kind": "style", "default": None},
        },
        "selection": True,
        "source": False,
    },
    "node-markers": {
        "function": "add_node_markers",
        "parameters": {
            "marker": {"kind": "value", "default": "o"},
            "size": {"kind": "value", "default": 8},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": 1.0},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
            "style": {"kind": "style", "default": None},
        },
        "selection": True,
        "source": False,
    },
    "edge-markers": {
        "function": "add_edge_markers",
        "parameters": {
            "marker": {"kind": "value", "default": "o"},
            "size": {"kind": "value", "default": 8},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": 1.0},
            "xshift": {"kind": "number", "default": 0.0},
            "yshift": {"kind": "number", "default": 0.0},
            "style": {"kind": "style", "default": None},
        },
        "selection": True,
        "source": False,
    },
    "tip-text": {
        "function": "add_tip_text",
        "parameters": {
            "labels": {"kind": "value", "default": "name"},
            "italic": {"kind": "bool", "default": False},
            "bold": {"kind": "bool", "default": False},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": 1.0},
            "font_size": {"kind": "number", "default": None},
            "font_family": {"kind": "value", "default": None},
            "font_weight": {"kind": "value", "default": None},
            "text_anchor": {"kind": "value", "default": None},
            "angle": {"kind": "value", "default": None},
            "offset_depth": {"kind": "number", "default": None},
            "offset_span": {"kind": "number", "default": None},
            "style": {"kind": "style", "default": None},
        },
        "selection": True,
        "source": False,
    },
    "tip-markers": {
        "function": "add_tip_markers",
        "parameters": {
            "align": {"kind": "bool", "default": None},
            "marker": {"kind": "value", "default": "o"},
            "size": {"kind": "value", "default": 8},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": 1.0},
            "style": {"kind": "style", "default": None},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
        },
        "selection": True,
        "source": False,
    },
    "tip-tiles": {
        "function": "add_tip_tiles",
        "parameters": {
            "color": {"kind": "value", "default": None},
            "depth": {"kind": "number", "default": None},
            "offset": {"kind": "value", "default": 0.0},
            "opacity": {"kind": "value", "default": 1.0},
            "style": {"kind": "style", "default": None},
            "below": {"kind": "bool", "default": True},
            "label": {"kind": "value", "default": None},
            "label_angle": {"kind": "number", "default": None},
            "label_gap": {"kind": "number", "default": 8.0},
            "label_style": {"kind": "style", "default": None},
        },
        "selection": True,
        "source": False,
    },
    "tip-bars": {
        "function": "add_tip_bars",
        "parameters": {
            "data": {"kind": "value", "default": None},
            "color": {"kind": "value", "default": None},
            "depth": {"kind": "number", "default": 100.0},
            "offset": {"kind": "value", "default": None},
            "width": {"kind": "value", "default": 0.8},
            "opacity": {"kind": "value", "default": None},
            "style": {"kind": "style", "default": None},
            "below": {"kind": "bool", "default": True},
            "hover": {"kind": "bool", "default": True},
        },
        "selection": True,
        "source": False,
    },
    "edges": {
        "function": "add_edges",
        "parameters": {
            "color": {"kind": "value", "default": None},
            "width": {"kind": "value", "default": 2.0},
            "opacity": {"kind": "value", "default": 1.0},
            "xshift": {"kind": "number", "default": 0.0},
            "yshift": {"kind": "number", "default": 0.0},
            "use_color_gradient": {"kind": "bool", "default": False},
            "stroke_linecap": {"kind": "value", "default": "round"},
            "stroke_linejoin": {"kind": "value", "default": None},
            "stroke_dasharray": {"kind": "value", "default": None},
        },
        "selection": True,
        "selection_default": "all",
        "source": False,
    },
    "node-pies": {
        "function": "add_node_pie_markers",
        "parameters": {
            "data": {"kind": "value", "required": True},
            "size": {"kind": "value", "default": 10},
            "colors": {"kind": "value", "default": None},
            "ostroke": {"kind": "string", "default": "#262626"},
            "ostroke_width": {"kind": "number", "default": 1.5},
            "istroke": {"kind": "string", "default": "#262626"},
            "istroke_width": {"kind": "number", "default": 0.0},
            "rotate": {"kind": "number", "default": -45},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
        },
        "selection": True,
        "source": False,
    },
    "edge-pies": {
        "function": "add_edge_pie_markers",
        "parameters": {
            "data": {"kind": "value", "required": True},
            "size": {"kind": "value", "default": 10},
            "colors": {"kind": "value", "default": None},
            "ostroke": {"kind": "string", "default": "#262626"},
            "ostroke_width": {"kind": "number", "default": 1.5},
            "istroke": {"kind": "string", "default": "#262626"},
            "istroke_width": {"kind": "number", "default": 0.0},
            "rotate": {"kind": "number", "default": -45},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
        },
        "selection": True,
        "source": False,
    },
    "node-bars": {
        "function": "add_node_bars",
        "parameters": {
            "bar_min": {"kind": "value", "required": True},
            "bar_max": {"kind": "value", "required": True},
            "color": {"kind": "value", "default": None},
            "size": {"kind": "value", "default": 0.5},
            "opacity": {"kind": "value", "default": 0.7},
            "xshift": {"kind": "number", "default": 0},
            "yshift": {"kind": "number", "default": 0},
            "style": {"kind": "style", "default": None},
            "z_index": {"kind": "integer", "default": 0},
        },
        "selection": True,
        "source": False,
    },
    "tip-paths": {
        "function": "add_tip_paths",
        "parameters": {
            "spans": {"kind": "value", "default": None},
            "ends": {"kind": "value", "default": None},
            "depth": {"kind": "number", "default": 100.0},
            "offset_start": {"kind": "number", "default": 0.0},
            "offset_end": {"kind": "number", "default": 0.0},
            "offset_span": {"kind": "number", "default": 0.0},
            "color": {"kind": "value", "default": None},
            "opacity": {"kind": "value", "default": None},
            "style": {"kind": "style", "default": None},
            "bezier_fractions": {"kind": "value", "default": None},
            "below": {"kind": "bool", "default": True},
            "hover": {"kind": "value", "default": True},
        },
        "selection": True,
        "source": False,
    },
    "legend": {
        "function": "add_legend_from_annotation_marker",
        "parameters": {
            "side": {"kind": "value", "default": "height"},
            "position": {"kind": "value", "default": None},
            "offset": {"kind": "value", "default": (0, 0)},
            "gap": {"kind": "number", "default": 15},
            "marker": {"kind": "value", "default": "s", "inherited": True},
            "size": {"kind": "value", "default": 10},
            "spacing": {"kind": "number", "default": 8},
            "label": {"kind": "value", "default": None, "inherited": True},
            "marker_style": {"kind": "style", "default": None},
            "label_style": {"kind": "style", "default": None},
            "title_style": {"kind": "style", "default": None},
            "labels": {"kind": "value", "default": None},
        },
        "selection": False,
        "source": True,
    },
    "color-scale": {
        "function": "add_color_scale_from_annotation_marker",
        "parameters": {
            "side": {"kind": "value", "default": "span"},
            "position": {"kind": "value", "default": None},
            "offset": {"kind": "value", "default": (0, 0)},
            "gap": {"kind": "number", "default": 15},
            "orientation": {"kind": "value", "default": "auto"},
            "length": {"kind": "number", "default": None},
            "thickness": {"kind": "number", "default": 12},
            "limits": {"kind": "value", "default": None},
            "ticks": {"kind": "value", "default": None},
            "tick_labels": {"kind": "value", "default": None},
            "tick_length": {"kind": "number", "default": 5},
            "tick_style": {"kind": "style", "default": None},
            "tick_label_style": {"kind": "style", "default": None},
            "label": {"kind": "value", "default": None},
            "label_style": {"kind": "style", "default": None},
            "style": {"kind": "style", "default": None},
        },
        "selection": False,
        "source": True,
    },
    "tree-scale": {
        "function": "add_axes_scale_bar_to_tree",
        "parameters": {
            "show_spine": {"kind": "bool", "default": True},
            "show_ticks": {"kind": "bool", "default": True},
            "show_tick_labels": {"kind": "bool", "default": True},
            "label": {"kind": "value", "default": None},
            "label_center": {"kind": "value", "default": "spine"},
            "label_style": {"kind": "style", "default": None},
            "label_offset": {"kind": "number", "default": None},
            "tick_locations": {"kind": "value", "default": None},
            "ticks_near": {"kind": "number", "default": 0},
            "ticks_far": {"kind": "number", "default": 5},
            "ticks_style": {"kind": "style", "default": None},
            "tick_labels_style": {"kind": "style", "default": None},
            "tick_labels_offset": {"kind": "number", "default": 6},
            "spine_style": {"kind": "style", "default": None},
            "padding": {"kind": "number", "default": 15.0},
            "expand_margin": {"kind": "value", "default": None},
            "scale": {"kind": "number", "default": 1.0},
            "formatter": {"kind": "value", "default": None},
            "precision": {"kind": "integer", "default": 6},
            "trim": {"kind": "value", "default": "-"},
            "align": {"kind": "bool", "default": True},
        },
        "selection": False,
        "source": False,
    },
    "mark-scale": {
        "function": "add_axes_scale_bar_to_mark",
        "parameters": {
            "show_spine": {"kind": "bool", "default": True},
            "show_ticks": {"kind": "bool", "default": True},
            "show_tick_labels": {"kind": "bool", "default": True},
            "label": {"kind": "value", "default": None},
            "label_center": {"kind": "value", "default": "spine"},
            "label_style": {"kind": "style", "default": None},
            "label_offset": {"kind": "number", "default": None},
            "tick_locations": {"kind": "value", "default": None},
            "ticks_near": {"kind": "number", "default": 0},
            "ticks_far": {"kind": "number", "default": 5},
            "ticks_style": {"kind": "style", "default": None},
            "tick_labels_style": {"kind": "style", "default": None},
            "tick_labels_offset": {"kind": "number", "default": 6},
            "spine_style": {"kind": "style", "default": None},
            "padding": {"kind": "number", "default": 15.0},
            "expand_margin": {"kind": "value", "default": None},
            "scale": {"kind": "number", "default": 1.0},
            "formatter": {"kind": "value", "default": None},
            "precision": {"kind": "integer", "default": 6},
            "trim": {"kind": "value", "default": "-"},
            "align": {"kind": "bool", "default": True},
        },
        "selection": False,
        "source": True,
    },
}

# These are intentionally restricted to serializable, supported CLI arguments.
DRAW_FIELDS = {
    "height": "number",
    "width": "number",
    "layout": "string",
    "tree_style": "string",
    "padding": "number",
    "scale_bar": "scale",
    "use_edge_lengths": "bool",
    "node_mask": "mask",
    "edge_mask": "mask",
    "node_labels": "labels",
    "edge_labels": "labels",
    "tip_labels": "labels",
    "tip_labels_align": "bool",
    "tip_labels_angles": "value",
    "node_markers": "value",
    "node_hover": "labels",
    "node_sizes": "value",
    "node_colors": "value",
    "edge_widths": "value",
    "edge_colors": "value",
    "tip_labels_colors": "value",
    "edge_type": "string",
    "root_stem": "bool",
    "label": "string",
    **{
        key: "style"
        for key in (
            "node_style",
            "node_labels_style",
            "edge_style",
            "edge_labels_style",
            "edge_align_style",
            "tip_labels_style",
        )
    },
}


def field_schema(kind):
    """Return the JSON shape accepted by the corresponding adapter."""
    feature_name = {"type": "string", "minLength": 1}
    transforms = {
        "format": {
            "type": "string",
            "description": (
                "One-value Python brace format; invalid syntax or incompatible values "
                "raise errors. Missing-value handling follows the label method."
            ),
        },
        "cmap": {
            "type": "string", "minLength": 1,
            "description": (
                "Named color map. Strings are categories; numeric values are "
                "quantitative with continuous maps and categorical with palettes. "
                "Declared state order includes unused states. Missing values are "
                "transparent; automatic numeric constants use the midpoint. "
                "Probability vectors need scalar extraction "
                "or pie markers. Display masks do not change mapping domains."
            ),
        },
        "range": {
            "type": "array",
            "prefixItems": [
                {"type": "number"},
                {"type": "number"},
                {"type": ["number", "null"]},
            ],
            "maxItems": 3,
            "description": (
                "Optional output endpoints and missing replacement. Reversed and equal "
                "endpoints are allowed; constants map to the midpoint. Null as the "
                "third item rejects missing data. Numeric measurements are required; "
                "categorical and probability features must be transformed explicitly."
            ),
        },
    }
    feature = {
        "oneOf": [
            {
                "type": "object",
                "properties": {"feature": feature_name},
                "required": ["feature"],
                "additionalProperties": False,
            }
        ]
        + [
            {
                "type": "object",
                "properties": {"feature": feature_name, key: shape},
                "required": ["feature", key],
                "additionalProperties": False,
            }
            for key, shape in transforms.items()
        ]
    }
    shapes = {
        "number": {"type": ["number", "null"]},
        "integer": {"type": ["integer", "null"]},
        "string": {"type": ["string", "null"]},
        "bool": {"type": ["boolean", "null"]},
        "scale": {"type": ["boolean", "number", "null"]},
        "style": {
            "description": (
                "CSS properties; hyphens and underscores identify the same key. "
                "Duplicate spellings and empty properties or values are rejected."
            ),
            "type": ["object", "null"],
            "additionalProperties": {
                "type": ["string", "number", "boolean", "array", "null"]
            },
        },
        "labels": {
            "anyOf": [{"type": ["boolean", "string", "array", "null"]}, feature]
        },
        "value": {
            "anyOf": [
                {"type": ["number", "boolean", "string", "array", "null"]},
                feature,
            ]
        },
        "mask": {
            "anyOf": [
                {"type": ["boolean", "null"]},
                {"type": "array", "items": {"type": "boolean"}},
                {
                    "type": "object",
                    "properties": {
                        "groups": {
                            "type": "array",
                            "items": {"type": "boolean"},
                            "minItems": 3,
                            "maxItems": 3,
                        }
                    },
                    "required": ["groups"],
                    "additionalProperties": False,
                },
            ]
        },
    }
    return shapes[kind]


def object_schema(fields):
    """Describe a closed set of serializable arguments."""
    return {
        "type": "object",
        "properties": {k: field_schema(v) for k, v in fields.items()},
        "additionalProperties": False,
    }


def draw_schema():
    """Return the schema for drawing arguments."""
    from toytree.utils.src.layout_validation import LAYOUT_PATTERN

    result = object_schema(DRAW_FIELDS)
    result["properties"]["layout"].update(
        pattern=LAYOUT_PATTERN,
        description=(
            "r/l/u/d, c, cN, cA-B, or an unambiguous prefix of unrooted "
            "(at least un). Case and surrounding whitespace are ignored. "
            "Circular spans must be in (0, 360]; endpoints are nonnegative "
            "integers and unequal. Null inherits the base style."
        ),
    )
    result["x-cli-output"] = {
        "protection": (
            "Resolved graphic/specification paths " "cannot alias the input tree."
        ),
        "validation": (
            "Syntax before input; feature values and lengths "
            "before publishing a specification."
        ),
    }
    for key in ("width", "height"):
        result["properties"][key]["exclusiveMinimum"] = 0
    result["properties"]["padding"]["minimum"] = 0
    result["properties"]["scale_bar"] = {
        "anyOf": [
            {"type": ["boolean", "null"]},
            {"type": "number", "exclusiveMinimum": 0},
        ],
    }
    return result


def annotation_field_schema(method, key, field):
    """Tree-independent contracts, also applied when replaying saved JSON."""
    shape = field_schema(field["kind"])
    nonnegative = {
        "font_size",
        "gap",
        "spacing",
        "label_gap",
        "tick_length",
        "padding",
        "precision",
    }
    positive = {"depth", "length", "thickness", "scale"}
    if key in nonnegative:
        shape["minimum"] = 0
    if key in positive:
        shape["exclusiveMinimum"] = 0
    if key in {"size", "width", "opacity", "angle"}:
        numeric = {"type": "number"}
        if key != "angle":
            numeric["minimum"] = 0
        if key == "opacity" or (key == "width" and method == "tip-bars"):
            numeric["maximum"] = 1
        shape = {
            "anyOf": [
                numeric,
                {"type": "array", "items": numeric},
                {"type": "string", "minLength": 1},
                {"type": "null"},
                # Feature descriptors retain the explicit mapping vocabulary.
                field_schema("value")["anyOf"][1],
            ]
        }
        if method == "legend" and key == "size":
            shape = {"type": "number", "exclusiveMinimum": 0}
    if method == "tip-bars" and key == "width":
        shape = {"type": "number", "exclusiveMinimum": 0, "maximum": 1}
    if key == "data" and method == "tip-bars":
        shape = {
            "anyOf": [
                {"type": "null"},
                {"type": "string", "minLength": 1},
                {
                    "type": "array",
                    "minItems": 1,
                    "items": {"type": "number", "minimum": 0},
                },
                {
                    "type": "object",
                    "properties": {"feature": {"type": "string", "minLength": 1}},
                    "required": ["feature"],
                    "additionalProperties": False,
                },
            ]
        }
    feature = {
        "type": "object",
        "properties": {"feature": {"type": "string", "minLength": 1}},
        "required": ["feature"],
        "additionalProperties": False,
    }
    feature_name = {"type": "string", "minLength": 1}
    if method in {"node-pies", "edge-pies"} and key == "data":
        # Scientific checks apply to selected rows at render time. Nulls allow
        # missing components on unselected rows without nonstandard JSON NaNs.
        component = {"type": ["number", "null"]}
        vector = {"type": "array", "minItems": 1, "items": component}
        shape = {
            "anyOf": [
                feature_name,
                feature,
                vector,
                {"type": "array", "minItems": 1, "items": vector},
            ]
        }
    if key == "colors":
        shape = {
            "anyOf": [
                {"type": "null"},
                feature_name,
                {"type": "array", "minItems": 1, "items": feature_name},
            ]
        }
    if key in {"ostroke_width", "istroke_width"}:
        shape = {"type": "number", "minimum": 0}
    if key in {"bar_min", "bar_max", "spans", "ends"}:
        shape = {
            "anyOf": [
                feature_name,
                feature,
                {"type": "array", "minItems": 1, "items": {"type": "number"}},
            ]
        }
        shape["anyOf"].append(
            {"type": "number"} if key.startswith("bar_") else {"type": "null"}
        )
    if key == "bezier_fractions":
        shape = {
            "type": ["array", "null"],
            "minItems": 2,
            "maxItems": 2,
            "items": {"type": "number", "minimum": 0, "maximum": 1},
        }
    if method == "tip-paths" and key == "hover":
        shape = {
            "anyOf": [
                {"type": ["boolean", "null"]},
                feature_name,
                feature,
                {"type": "array", "items": {"type": "string"}},
            ]
        }
    if key == "z_index":
        shape = {"type": "integer"}
    if key in {"position", "limits"} or (
        key == "offset" and method in {"legend", "color-scale"}
    ):
        shape = {
            "type": ["array", "null"],
            "minItems": 2,
            "maxItems": 2,
            "items": {"type": "number"},
        }
    elif key == "offset":
        shape = field_schema("number")
    choices = {
        "side": [
            "span",
            "span+",
            "span-",
            "height",
            "height+",
            "height-",
            "left",
            "right",
            "top",
            "bottom",
        ],
        "orientation": ["auto", "horizontal", "vertical"],
        "stroke_linecap": ["butt", "round", "square"],
        "stroke_linejoin": [None, "miter", "round", "bevel"],
        "text_anchor": [None, "start", "middle", "end"],
        "trim": ["k", ".", "0", "-"],
        "label_center": ["axis", "spine"],
    }
    if key in choices:
        shape = {"enum": choices[key]}
    return shape


def annotation_discovery():
    """Describe capabilities while preserving the ordered method-name list."""
    return {
        "methods": list(ANNOTATIONS),
        "details": {
            method: {
                "description": METHOD_HELP[method][0],
                "details": " ".join(METHOD_DETAILS[method]),
                "selection": entry["selection"],
                "source_required": bool(entry["source"]),
                "schema_command": f"toytree annotate {method} --schema",
            }
            for method, entry in ANNOTATIONS.items()
        },
    }


def annotation_schema(method):
    """Return the argument schema for one registered annotation."""
    entry = ANNOTATIONS[method]
    result = object_schema({k: v["kind"] for k, v in entry["parameters"].items()})
    from ._annotation_options import parameter_help

    for key, field in entry["parameters"].items():
        result["properties"][key] = annotation_field_schema(method, key, field)
        result["properties"][key]["description"] = parameter_help(method, key, field)
        if field.get("required"):
            result.setdefault("required", []).append(key)
        elif not field.get("inherited"):
            result["properties"][key]["default"] = field["default"]
    result["title"] = f"toytree annotate {method}"
    result["x-source-required"] = bool(entry["source"])
    result["description"] = " ".join(METHOD_DETAILS[method]) + (
        " Append instructions without parsing the tree. Render checks feature values, "
        "array sizes, selector matches, and source-mark compatibility."
    )
    if entry["selection"]:
        result["properties"]["selection"] = {
            "description": (
                "Union of names, integer indices, idx:integer, name:literal, "
                "or ~regex; "
                "matches use node-index order. Tip methods intersect with tips; edges "
                "are identified by their child node. "
                "Omission preserves method defaults."
            ),
            "oneOf": [
                {
                    "type": "object",
                    "properties": {
                        "show": {"enum": ["all", "none", "tips", "internal", "root"]}
                    },
                    "required": ["show"],
                    "additionalProperties": False,
                },
                {
                    "type": "object",
                    "properties": {
                        "nodes": {
                            "type": "array",
                            "items": {"type": ["integer", "string"], "minLength": 1},
                            "minItems": 1,
                        }
                    },
                    "required": ["nodes"],
                    "additionalProperties": False,
                },
            ],
        }
    return result


def validate_annotation_arguments(method, arguments):
    """Validate serializable arguments without loading a tree or plotting."""
    check(arguments, annotation_schema(method), f"annotate {method}")
    from ._figure_validation import validate_style
    from ._selectors import validate_selectors

    for key, field in ANNOTATIONS[method]["parameters"].items():
        if field["kind"] == "style":
            validate_style(arguments.get(key), f"annotate {method}.{key}")
    from toytree.utils.src.label_format import validate_format_mapping

    for key, field in ANNOTATIONS[method]["parameters"].items():
        if key == "labels" or field["kind"] == "labels":
            validate_format_mapping(arguments.get(key), f"annotate {method}.{key}")
    selection = arguments.get("selection", {})
    if "nodes" in selection:
        validate_selectors(selection["nodes"])
    if arguments.get("limits") is not None:
        lower, upper = arguments["limits"]
        if lower >= upper:
            raise ValueError("--limits must be increasing")
    fractions = arguments.get("bezier_fractions")
    if fractions is not None and fractions[0] >= fractions[1]:
        raise ValueError("--bezier-fractions requires first < second")
    if method == "node-bars":
        low, high = arguments["bar_min"], arguments["bar_max"]

        def numeric(value):
            return type(value) in (int, float) or isinstance(value, list)

        if numeric(low) and numeric(high):
            left = low if isinstance(low, list) else [low]
            right = high if isinstance(high, list) else [high]
            if not isinstance(low, list):
                left *= len(right)
            if not isinstance(high, list):
                right *= len(left)
            if len(left) != len(right) or any(a > b for a, b in zip(left, right)):
                raise ValueError(
                    "--bar-min and --bar-max must have matching ordered bounds"
                )


def figure_schema():
    """Return the complete versioned figure schema."""
    layers = []
    for method, entry in ANNOTATIONS.items():
        layer = {
            "type": "object",
            "properties": {
                "id": {"type": "string", "minLength": 1},
                "method": {"const": method},
                "arguments": annotation_schema(method),
            },
            "required": ["id", "method", "arguments"],
            "additionalProperties": False,
        }
        if entry["source"]:
            layer["properties"]["source"] = {"type": "string", "minLength": 1}
            layer["required"].append("source")
        layers.append(layer)
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "ToyTree figure specification v1",
        "type": "object",
        "properties": {
            "kind": {"const": "toytree.figure"},
            "schema_version": {"const": 1},
            "creator": {"type": "string"},
            "tree": {"type": "string", "minLength": 1},
            "draw": draw_schema(),
            "background": {"type": "string"},
            "layers": {"type": "array", "items": {"oneOf": layers}},
        },
        "required": [
            "kind",
            "schema_version",
            "creator",
            "tree",
            "draw",
            "background",
            "layers",
        ],
        "additionalProperties": False,
    }


def check(value, schema, path="spec"):
    """Validate the deliberately small JSON Schema vocabulary emitted here."""
    import math

    for union in ("anyOf", "oneOf"):
        if union in schema:
            matches = 0
            for sub in schema[union]:
                try:
                    check(value, sub, path)
                    matches += 1
                except ValueError:
                    pass
            if matches < 1 or (union == "oneOf" and matches != 1):
                raise ValueError(f"{path}: unsupported value or fields")
            return
    if "const" in schema and (
        type(value) is not type(schema["const"]) or value != schema["const"]
    ):
        raise ValueError(f"{path}: expected {schema['const']!r}")
    if "enum" in schema and value not in schema["enum"]:
        raise ValueError(f"{path}: invalid choice")

    def finite_number(item):
        if type(item) not in (int, float):
            return False
        try:
            return math.isfinite(item)
        except OverflowError:
            return False

    types = {
        "null": lambda v: v is None,
        "boolean": lambda v: type(v) is bool,
        "number": finite_number,
        "integer": lambda v: type(v) is int,
        "string": lambda v: isinstance(v, str),
        "array": lambda v: isinstance(v, list),
        "object": lambda v: isinstance(v, dict),
    }
    allowed = schema.get("type")
    if allowed and not any(
        types[t](value) for t in ([allowed] if isinstance(allowed, str) else allowed)
    ):
        raise ValueError(f"{path}: expected {allowed}")
    if type(value) in (int, float):
        if "minimum" in schema and value < schema["minimum"]:
            raise ValueError(f"{path}: must be at least {schema['minimum']}")
        if "maximum" in schema and value > schema["maximum"]:
            raise ValueError(f"{path}: must be at most {schema['maximum']}")
        if "exclusiveMinimum" in schema and value <= schema["exclusiveMinimum"]:
            raise ValueError(
                f"{path}: must be greater than {schema['exclusiveMinimum']}"
            )
    if isinstance(value, dict):
        for key in schema.get("required", []):
            if key not in value:
                raise ValueError(f"{path}: missing {key}")
        props = schema.get("properties", {})
        for key, item in value.items():
            if key in props:
                check(item, props[key], f"{path}.{key}")
            elif schema.get("additionalProperties") is False:
                raise ValueError(f"{path}: unsupported field {key}")
            elif isinstance(schema.get("additionalProperties"), dict):
                check(item, schema["additionalProperties"], f"{path}.{key}")
    if isinstance(value, list):
        if len(value) < schema.get("minItems", 0) or len(value) > schema.get(
            "maxItems", float("inf")
        ):
            raise ValueError(f"{path}: invalid array length")
        for idx, item in enumerate(value):
            prefix = schema.get("prefixItems", [])
            if idx < len(prefix):
                check(item, prefix[idx], f"{path}[{idx}]")
            elif "items" in schema:
                check(item, schema["items"], f"{path}[{idx}]")
    if isinstance(value, str) and "pattern" in schema:
        import re

        if not re.search(schema["pattern"], value):
            raise ValueError(f"{path}: invalid syntax; {schema.get('description', '')}")
    if isinstance(value, str) and len(value) < schema.get("minLength", 0):
        raise ValueError(f"{path}: cannot be empty")
