"""Tree-independent syntax checks for terminal previews."""

import ast
import re

from toytree.utils.src.exceptions import TreeNodeError

_PATTERN = re.compile(r"^\s*([^=!<>\s]+)\s*(<=|>=|!=|=|<|>)\s*(.+?)\s*$")


def parse_feature_predicate(expression):
    """Check syntax without interpreting operands using feature metadata."""
    if expression is None:
        return None
    match = _PATTERN.fullmatch(expression) if isinstance(expression, str) else None
    if not match:
        raise TreeNodeError("heavy must be a selector like 'support>95' or 'group=A'.")
    feature, op, raw = match.groups()
    raw = raw.strip()
    if not raw:
        raise TreeNodeError(
            "Predicate requires a value; use quoted text for an empty string."
        )
    if raw.startswith(("=", "!", "<", ">")):
        raise TreeNodeError("Invalid predicate operator; use =, !=, <, <=, >, or >=.")
    if raw.startswith(('"', "'")):
        try:
            value = ast.literal_eval(raw)
        except (SyntaxError, ValueError) as exc:
            raise TreeNodeError("Invalid quoted predicate value.") from exc
        if not isinstance(value, str):
            raise TreeNodeError("Quoted predicate values must be strings.")
    elif raw.startswith(("[", "{", "(")):
        raise TreeNodeError(
            "Container predicates are unsupported; select a scalar feature."
        )
    if raw.lower() in {"nan", "null"} and op not in {"=", "!="}:
        raise TreeNodeError("heavy numeric comparisons require a finite numeric value.")
    return feature, op, raw


def validate_view_format(fmt):
    """Validate terminal formats with the shared one-value syntax rules."""
    from toytree.utils.src.label_format import validate_label_format

    validate_label_format(fmt, "preview")
