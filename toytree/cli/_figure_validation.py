"""Tree-independent checks shared by figure flags and saved instructions."""

import json


def validate_style(style, option):
    """Reject ambiguous CSS spellings without imposing renderer-specific rules."""
    if style is None:
        return
    seen = set()
    for key, value in style.items():
        normalized = key.strip().replace("_", "-")
        if not normalized:
            raise ValueError(f"{option} has an empty CSS property")
        if normalized in seen:
            raise ValueError(f"{option} has duplicate CSS properties")
        if isinstance(value, str) and not value.strip():
            raise ValueError(f"{option} has an empty CSS value")
        seen.add(normalized)


def parse_style(values, option):
    """Parse style flags, checking duplicate keys before constructing a dict."""
    from ._figure_cli import value
    from ._subparser_helpers import _parse_style_kv

    result = {}
    seen = set()
    for item in values or []:
        pair = _parse_style_kv([item], option)
        validate_style(pair, option)
        key, text = next(iter(pair.items()))
        normalized = key.replace("_", "-")
        if normalized in seen:
            raise ValueError(f"{option} has duplicate CSS properties")
        seen.add(normalized)
        result[key] = value(text)
    json.dumps(result, allow_nan=False)
    return result


def validate_draw_arguments(arguments):
    """Check drawing instructions before input reads or specification replay."""
    from toytree.utils.src.label_format import validate_format_mapping
    from toytree.utils.src.layout_validation import normalize_layout

    from ._figure_registry import check, draw_schema

    check(arguments, draw_schema(), "draw")
    if arguments.get("layout") is not None:
        normalize_layout(arguments["layout"])
    for key in ("node_labels", "edge_labels", "tip_labels"):
        validate_format_mapping(arguments.get(key), key)
