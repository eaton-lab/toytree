"""One-value brace-format validation shared by text and graphical labels."""

import string
from _string import formatter_field_name_split

from toytree.utils.src.exceptions import TreeNodeError


def validate_label_format(fmt, context="label"):
    """Validate a one-value brace format without assuming the value's dtype.

    Value-dependent format specifications and attribute/index lookups are
    checked when rendering nonmissing values. Callable formatters bypass this
    syntax check. Missing values never invoke a formatter.
    """
    if not isinstance(fmt, str):
        raise TreeNodeError(f"{context} formats must be brace-format strings.")
    automatic = 0
    manual = False

    def check(text, depth):
        nonlocal automatic, manual
        if depth < 0:
            raise ValueError("format nesting is too deep")
        for _, field, spec, conversion in string.Formatter().parse(text):
            if field is None:
                continue
            if conversion not in (None, "s", "r", "a"):
                raise ValueError("invalid conversion")
            first, rest = formatter_field_name_split(field)
            list(rest)  # Validate attribute/index syntax without evaluating it.
            if first == "":
                if manual or automatic:
                    raise ValueError("only one positional value is available")
                automatic += 1
            elif first == 0:
                if automatic:
                    raise ValueError("cannot mix automatic and explicit fields")
                manual = True
            else:
                raise ValueError("only positional field 0 is available")
            check(spec, depth - 1)

    try:
        check(fmt, 2)
    except ValueError as exc:
        raise TreeNodeError(f"Invalid {context} format {fmt!r}: {exc}.") from exc


def validate_format_mapping(value, context):
    """Check an explicit serializable feature/format mapping when present."""
    if isinstance(value, dict) and "format" in value:
        validate_label_format(value["format"], context)
