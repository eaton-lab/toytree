"""Typed, non-executable feature predicates shared by tree viewers."""

import ast
import math
import operator
import re
from numbers import Integral, Real

import numpy as np

from toytree.data._src.metadata.validation import is_missing_scalar
from toytree.utils.src.exceptions import TreeNodeError
from toytree.utils.src.view_validation import parse_feature_predicate

_OPS = {
    "=": operator.eq,
    "!=": operator.ne,
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
}
_ABSENT = object()


def compile_feature_predicate(tree, expression):
    """Validate a scalar feature comparison and return a node predicate.

    Quoted values are strings. Unquoted nan/null select missing values;
    declared categorical labels determine the type of other operands.
    Numeric comparisons never coerce stored strings or round integers.
    """
    if expression is None:
        return lambda node: False
    feature, op, raw = parse_feature_predicate(expression)
    metadata = tree.feature_metadata
    known = set(tree.features) | set(metadata)
    if feature not in known:
        raise TreeNodeError(f"Unknown predicate feature {feature!r}.")
    missing = raw.lower() in {"nan", "null"}
    states = metadata.get(feature, {}).get("state_labels", ())
    quoted = raw.startswith(('"', "'"))
    if quoted:
        try:
            rhs = ast.literal_eval(raw)
        except (SyntaxError, ValueError) as exc:
            raise TreeNodeError("Invalid quoted predicate value.") from exc
        if not isinstance(rhs, str):
            raise TreeNodeError("Quoted predicate values must be strings.")
    elif missing:
        rhs = None
    elif states and isinstance(states[0], str):
        rhs = raw
    elif raw.lower() in {"true", "false"}:
        rhs = raw.lower() == "true"
    elif re.fullmatch(r"[+-]?\d+", raw):
        rhs = int(raw)
    else:
        try:
            rhs = float(raw)
        except ValueError:
            rhs = raw
    ordering = op in {"<", "<=", ">", ">="}
    if ordering and (
        isinstance(rhs, bool) or not isinstance(rhs, Real) or not _finite(rhs)
    ):
        raise TreeNodeError("heavy numeric comparisons require a finite numeric value.")
    # Fail consistently before rendering, even for single tips or empty matches.
    for node in tree:
        value = getattr(node, feature, _ABSENT)
        if isinstance(value, np.generic):
            value = value.item()
        if value is _ABSENT or is_missing_scalar(value):
            continue
        if not isinstance(value, (str, Real, bool, np.bool_)):
            raise TreeNodeError(
                f"Container predicates are unsupported for {feature!r} at node "
                f"{node.idx}; select a scalar feature."
            )

    def predicate(node):
        value = getattr(node, feature, _ABSENT)
        if isinstance(value, np.generic):
            value = value.item()
        absent = value is _ABSENT or is_missing_scalar(value)
        if missing:
            return absent if op == "=" else not absent
        if absent:
            return False
        if isinstance(value, Real) and not _finite(value):
            return False
        if ordering:
            return (
                isinstance(value, Real)
                and not isinstance(value, bool)
                and _OPS[op](value, rhs)
            )
        # String labels and numeric values are deliberately distinct.
        same_kind = isinstance(value, str) == isinstance(rhs, str)
        same_kind = same_kind and (
            isinstance(value, (bool, np.bool_)) == isinstance(rhs, bool)
        )
        matched = same_kind and value == rhs
        return bool(matched) if op == "=" else not bool(matched)

    return predicate


def _finite(value):
    """Check finite numbers without converting arbitrarily large integers."""
    return isinstance(value, Integral) or math.isfinite(value)
