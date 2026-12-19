"""Prepare node-data instructions before consuming trees, files, or streams."""

import re

from ._publication import validate_destination
from ._selectors import validate_selectors

TABLE_OPTIONS = (
    "column_dtypes",
    "table_missing",
    "replace",
    "table_headers",
    "table_query_column",
    "table_query_regex",
    "table_allow_unmatched",
    "table_sep",
)
METADATA_OPTIONS = (
    "edge",
    "association",
    "state_labels",
    "state_label_dtype",
    "type",
    "note",
    "remove_note",
    "clear_metadata",
)
FLOAT_FORMAT = r"%[-+ #0]*\d*(?:\.\d+)?[eEfFgG]"


def metadata_requested(args):
    """Identify metadata edits independently of assignment values."""
    return any(getattr(args, name, None) for name in METADATA_OPTIONS)


def prepare_set(args):
    """Parse values once and leave tree-dependent interpretation for the setter."""
    from toytree.data._src.interchange import (
        parse_value,
        prepare_table_options,
        valid_feature,
    )
    from toytree.utils import ToytreeError

    supplied = set(getattr(args, "_explicit_options", ()))
    meta = metadata_requested(args)
    table_flags = any(
        getattr(args, name) is not None
        if name in {"table_missing", "table_query_column"}
        else getattr(args, name) != "\t"
        if name == "table_sep"
        else bool(getattr(args, name))
        for name in TABLE_OPTIONS
    ) or bool(supplied.intersection(TABLE_OPTIONS))
    mapping_flags = (
        args.feature is not None
        or args.assignments is not None
        or args.default is not None
        or args.inherit
        or args.dtype != "auto"
        or "dtype" in supplied
        or meta
    )
    if args.table is not None and (args.from_json is not None or mapping_flags):
        raise ToytreeError(
            "choose either table mode, JSON import, or --feature/--set mode"
        )
    if args.from_json is not None and (mapping_flags or table_flags):
        raise ToytreeError(
            "--from-json cannot be combined with mapping, metadata, or table options"
        )
    if args.table is None and table_flags:
        raise ToytreeError("table options require --table")
    if args.validate_only and args.output is not None:
        raise ToytreeError("--validate-only cannot be combined with --output")
    validate_destination(args.output)
    if args.table is not None:
        separator, dtypes = prepare_table_options(
            args.table_sep,
            args.table_query_column,
            args.table_headers,
            args.column_dtypes,
        )
        return {"separator": separator, "column_dtypes": dtypes}
    if args.from_json is not None:
        if not str(args.from_json):
            raise ToytreeError("--from-json requires a nonempty path")
        return {}
    if not args.feature:
        raise ToytreeError("provide --feature, --table, or --from-json")
    valid_feature(args.feature, writable=True)
    if args.inherit and not args.assignments:
        raise ToytreeError("--inherit requires --set assignments")
    if not args.assignments and args.default is None and not meta:
        raise ToytreeError("provide assignments, --default, or metadata edits")
    if "dtype" in supplied and not args.assignments and args.default is None:
        raise ToytreeError("--dtype requires --set or --default values")
    if args.edge and args.association == "node":
        raise ToytreeError("--edge conflicts with --association node")
    if args.state_label_dtype and args.state_labels is None:
        raise ToytreeError("--state-label-dtype requires --state-labels")
    if args.clear_metadata and args.remove_note:
        raise ToytreeError("--clear-metadata cannot be combined with --remove-note")
    pairs = []
    seen = set()
    for item in args.assignments or []:
        query, sep, text = item.partition("=")
        if not sep or not query:
            raise ToytreeError(f"--set requires query=value, got {item!r}")
        validate_selectors([query])
        if query in seen:
            raise ToytreeError(f"Duplicate node query: {query!r}")
        seen.add(query)
        pairs.append((query, parse_value(text, args.dtype)))
    notes = {}
    for item in args.note or []:
        key, sep, text = item.partition("=")
        if not key or not sep or key in notes:
            raise ToytreeError(f"Invalid or duplicate note assignment: {item}")
        notes[key] = parse_value(text)
    if args.remove_note and (
        any(not key for key in args.remove_note)
        or len(set(args.remove_note)) != len(args.remove_note)
    ):
        raise ToytreeError("--remove-note requires distinct nonempty keys")
    labels = None
    if args.state_labels is not None:
        if len(set(args.state_labels)) != len(args.state_labels):
            raise ToytreeError("state labels must be unique")
        if args.state_label_dtype:
            labels = [parse_value(v, args.state_label_dtype) for v in args.state_labels]
            if len(set(labels)) != len(labels):
                raise ToytreeError("state labels must be unique after dtype conversion")
    return {
        "pairs": pairs,
        "notes": notes,
        "labels": labels,
        "default": parse_value(args.default, args.dtype)
        if args.default is not None
        else None,
    }


def prepare_get(args):
    """Validate active presentation and selection options before reading input."""
    from toytree.data._src.interchange import valid_feature
    from toytree.utils import ToytreeError

    if args.long and (args.metadata or args.json or args.index_by_name):
        raise ToytreeError(
            "--long cannot be combined with --metadata, --json, or --index-by-name"
        )
    validate_destination(args.output)
    validate_selectors(args.nodes or [])
    if args.features is not None:
        if len(set(args.features)) != len(args.features):
            raise ToytreeError("Feature selection must not contain duplicates")
        for feature in args.features:
            valid_feature(feature)
    if args.json:
        return
    if args.float_format is not None:
        if not re.fullmatch(FLOAT_FORMAT, args.float_format):
            raise ToytreeError(
                "--float-format requires one floating conversion, e.g. %.6f or %.6g"
            )
        args.float_format % 1.25
    if not (args.human_readable or args.metadata) and (
        len(args.separator) != 1 or args.separator in "\r\n\0"
    ):
        raise ToytreeError("--separator must be one character for delimited output")
