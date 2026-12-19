"""Opt-in versioned schema envelope; never pickle data in text trees."""

import base64
import json
import math

from toytree.utils import ToytreeError

from ._text import protected_end

PREFIX = "[&&TOYTREE:metadata_v1="
PREFIX_V2 = "[&&TOYTREE:metadata_v2="


def _json_notes(value):
    """Reject lossy JSON coercions such as tuples and nonstring mapping keys."""
    if value is None or type(value) in (str, bool, int):
        return
    if type(value) is float and math.isfinite(value):
        return
    if isinstance(value, list):
        for item in value:
            _json_notes(item)
        return
    if isinstance(value, dict) and all(isinstance(key, str) for key in value):
        for item in value.values():
            _json_notes(item)
        return
    raise ToytreeError(
        "Text metadata notes must contain JSON-compatible values; "
        "use native transport for Python objects."
    )


def encode_schema(tree, features, internal_labels, version=1):
    """Validate and encode only features represented in the serialized tree."""
    from toytree.data._src.metadata import restore_metadata

    metadata = {
        key: value for key, value in tree.feature_metadata.items() if key in features
    }
    # Validate through an independent wrapper, leaving the caller untouched.
    from toytree.core.tree import ToyTree

    checked = object.__new__(ToyTree)
    checked.__dict__.update(tree.__dict__)
    restore_metadata(checked, metadata)
    for feature, entry in metadata.items():
        try:
            _json_notes(entry.get("notes", {}))
        except ToytreeError as exc:
            raise ToytreeError(
                f"Cannot serialize metadata for feature {feature!r}: {exc}"
            ) from exc
    try:
        data = json.dumps(
            {
                "features": metadata,
                "internal_labels": internal_labels,
                **({"typed_values": True} if version == 2 else {}),
            },
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
            sort_keys=True,
        ).encode()
    except (TypeError, ValueError) as exc:
        raise ToytreeError("Feature metadata cannot be encoded as JSON.") from exc
    return (
        (PREFIX_V2 if version == 2 else PREFIX)
        + base64.urlsafe_b64encode(data).decode()
        + "]"
    )


def _invalid_constant(value):
    raise ValueError(f"Nonfinite JSON value: {value}")


def _unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate schema key")
        result[key] = value
    return result


def extract_schema(text):
    """Remove a single root envelope; reject unknown versions or placement."""
    if "[&&TOYTREE:" not in text:
        return text, None, {}
    idx = 0
    found = None
    span = None
    while idx < len(text):
        if text[idx] in "'[{":
            end = protected_end(text, idx)
            if text.startswith("[&&TOYTREE:", idx):
                if found is not None or not text.startswith((PREFIX, PREFIX_V2), idx):
                    raise ToytreeError(
                        "Duplicate or unsupported ToyTree metadata envelope."
                    )
                if text[end + 1 :].strip() != ";":
                    raise ToytreeError(
                        "ToyTree metadata must be the final root comment."
                    )
                try:
                    data = base64.b64decode(
                        text[idx + len(PREFIX) : end], altchars=b"-_", validate=True
                    )
                    found = json.loads(
                        data,
                        object_pairs_hook=_unique_pairs,
                        parse_constant=_invalid_constant,
                    )
                except (ValueError, UnicodeError) as exc:
                    raise ToytreeError("Malformed ToyTree metadata envelope.") from exc
                if (
                    not isinstance(found, dict)
                    or "features" not in found
                    or set(found) - {"features", "internal_labels", "typed_values"}
                    or not isinstance(found["features"], dict)
                ):
                    raise ToytreeError("Malformed ToyTree feature schema.")
                if text.startswith(PREFIX_V2, idx):
                    if found.get("typed_values") is not True:
                        raise ToytreeError(
                            "Malformed v2 metadata encoding declaration."
                        )
                elif "typed_values" in found:
                    raise ToytreeError("Typed values require metadata version 2.")
                if (
                    "internal_labels" in found
                    and found["internal_labels"] is not None
                    and not isinstance(found["internal_labels"], str)
                ):
                    raise ToytreeError("Invalid schema internal_labels hint.")
                span = idx, end + 1
            idx = end + 1
        else:
            idx += 1
    if span is None:
        return text, None, {}
    return (
        text[: span[0]] + text[span[1] :],
        found["features"],
        {key: value for key, value in found.items() if key != "features"},
    )


def apply_schema(tree, metadata, *, typed_values=False):
    """Restore declared semantics and reject incompatible serialized ownership."""
    if metadata is None:
        return tree
    from toytree.data._src.metadata import restore_metadata

    missing = set(metadata) - set(tree.features)
    if missing:
        raise ToytreeError(
            f"Schema names features absent from tree data: {sorted(missing)}"
        )
    for feature, entry in metadata.items():
        if isinstance(entry, dict) and "association" in entry:
            actual = "edge" if feature in tree.edge_features else "node"
            if entry["association"] != actual:
                raise ToytreeError(
                    f"Schema association conflicts with Newick placement for {feature}."
                )
    merged = tree.feature_metadata
    for key, value in metadata.items():
        if not isinstance(value, dict):
            raise ToytreeError("Each feature schema must be a mapping.")
        merged[key] = {**merged.get(key, {}), **value}
    restore_metadata(tree, merged)
    # Legacy comments cannot retain container types; v2 explicitly encodes them.
    for key, entry in metadata.items():
        if not typed_values and entry.get("type") == "probabilities":
            for node in tree:
                value = getattr(node, key, None)
                if isinstance(value, list):
                    setattr(node, key, tuple(value))
    return tree
