"""Restricted, deterministic value encoding for metadata version 2."""

import json
import math
import re

from toytree.utils import ToytreeError

TOKEN = "TT2_"
_SAFE_TEXT = re.compile(r"[\w.-]+\Z")
_SCALAR_TAGS = {str: "str", bool: "bool", int: "int"}
_SCALAR_TYPES = {"str": str, "bool": bool, "int": int}
_NATIVE_TYPES = (str, bool, int, float, list, tuple, dict, type(None))


def _is_native_value(value):
    """Whether lossless encoding preserves every value/type in this object.

    Only exact builtin types qualify. NumPy scalars/arrays and subclasses are
    normalized, so their encoded interpretation must be validated separately.
    """
    kind = type(value)
    if kind in (list, tuple):
        return all(_is_native_value(item) for item in value)
    if kind is dict:
        return all(
            type(key) is str and _is_native_value(item) for key, item in value.items()
        )
    return kind in (str, bool, int, float, type(None))


def pack(value, formatter=None):
    """Normalize supported values into explicitly tagged JSON data."""
    # Native values dominate CLI transport. Resolve optional normalizers only
    # when needed, rather than importing them for every nested scalar.
    if type(value) not in _NATIVE_TYPES:
        import numpy as np
        import pandas as pd

        if value is pd.NA or value is pd.NaT:
            value = None
        if isinstance(value, np.ndarray):
            value = value.tolist()
        elif isinstance(value, np.generic):
            value = value.item()
    if value is None:
        return ["null"]
    if type(value) is int and formatter is not None:
        from decimal import Decimal

        # Formatting must not round large integers through binary64 first.
        formatted = Decimal(formatter(value))
        if formatted == formatted.to_integral_value():
            value = int(formatted)
        else:
            return ["float", repr(float(formatted))]
    if type(value) in (str, bool, int):
        return [_SCALAR_TAGS[type(value)], value]
    if type(value) is float:
        if formatter is not None and math.isfinite(value):
            value = float(formatter(value))
        return ["float", repr(value)]
    if type(value) in (list, tuple):
        return [
            "tuple" if isinstance(value, tuple) else "list",
            [pack(v, formatter) for v in value],
        ]
    if isinstance(value, dict) and all(isinstance(k, str) for k in value):
        return ["dict", [[k, pack(v, formatter)] for k, v in value.items()]]
    raise ToytreeError(f"Unsupported text metadata value type: {type(value).__name__}")


def unpack(value):
    """Decode only the documented tags, rejecting malformed values."""
    if not isinstance(value, list) or not value:
        raise ToytreeError("Malformed typed metadata value.")
    if value == ["null"]:
        return None
    if len(value) != 2:
        raise ToytreeError("Malformed typed metadata value.")
    tag, data = value
    if (
        isinstance(tag, str)
        and tag in _SCALAR_TYPES
        and type(data) is _SCALAR_TYPES[tag]
    ):
        return data
    if tag == "float" and isinstance(data, str):
        try:
            return float(data)
        except ValueError:
            pass
    if tag in ("tuple", "list") and isinstance(data, list):
        result = [unpack(v) for v in data]
        return tuple(result) if tag == "tuple" else result
    if tag == "dict" and isinstance(data, list):
        result = {}
        for entry in data:
            if (
                not isinstance(entry, list)
                or len(entry) != 2
                or not isinstance(entry[0], str)
                or entry[0] in result
            ):
                raise ToytreeError("Malformed typed metadata mapping.")
            result[entry[0]] = unpack(entry[1])
        return result
    raise ToytreeError("Unknown tag or malformed typed metadata value.")


def encode(value, formatter=None, *, normalized_values=None, reserved_tokens=()):
    """Keep unambiguous strings and finite floats readable; tag other values.

    Plain strings must survive the existing metadata parser unchanged, including
    custom delimiters. Numeric-looking text and the reserved TT2_ prefix remain
    encoded. This uses the existing v2 grammar, without introducing new tags.
    """
    data = pack(value, formatter)
    if normalized_values is not None and (
        formatter is not None or not _is_native_value(value)
    ):
        # Reuse the packed representation; no JSON parse or tree reconstruction.
        normalized_values.append(unpack(data))
    if data[0] == "float" and math.isfinite(float(data[1])):
        return data[1]
    if (
        data[0] == "str"
        and _SAFE_TEXT.fullmatch(data[1])
        and not data[1].startswith(TOKEN)
        and not any(token and token in data[1] for token in reserved_tokens)
    ):
        try:
            float(data[1])
        except ValueError:
            return data[1]
    return (
        TOKEN
        + json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        .encode()
        .hex()
    )


def decode(value):
    """Decode tagged tokens only inside an explicitly declared v2 record."""
    if not isinstance(value, str) or not value.startswith(TOKEN):
        return value
    try:
        return unpack(json.loads(bytes.fromhex(value[len(TOKEN) :])))
    except (ValueError, TypeError, UnicodeError) as exc:
        raise ToytreeError("Malformed typed metadata value.") from exc
