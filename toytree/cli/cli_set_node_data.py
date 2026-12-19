#!/usr/bin/env python
"""Edit values and metadata on a private tree, then publish portable output."""

import sys

from ._node_data_validation import metadata_requested, prepare_set


def _patched_metadata(tree, args, prepared):
    """Merge CLI edits; the public setter validates interpretation and values."""
    from toytree.cli._node_data import parse_value
    from toytree.utils import ToytreeError

    old = tree.feature_metadata.get(args.feature, {})
    metadata = dict(old) if args.clear_metadata or args.remove_note else {}
    if args.clear_metadata:
        metadata = {k: v for k, v in metadata.items() if k == "association"}
    if args.association or args.edge:
        metadata["association"] = args.association or "edge"
    if args.state_labels is not None:
        old_labels = old.get("state_labels", ())
        dtype = args.state_label_dtype or (
            "int" if old_labels and type(old_labels[0]) is int else "str"
        )
        metadata["state_labels"] = (
            prepared["labels"]
            if prepared["labels"] is not None
            else [parse_value(v, dtype) for v in args.state_labels]
        )
    if args.type:
        metadata["type"] = args.type
    notes = dict(metadata.get("notes", {}))
    for key in args.remove_note or []:
        if key not in notes:
            raise ToytreeError(f"Unknown note: {key}")
        notes.pop(key)
    notes.update(prepared["notes"])
    if notes or "notes" in metadata:
        metadata["notes"] = notes
    return metadata


def run_set_node_data(args):
    """Validate staged edits, including portable metadata serialization.

    Mapping and table updates retain untouched values. Table --replace fills
    unlisted nodes with NaN, matching the historical DataFrame importer. Metadata
    flags patch a single feature; generated JSON replaces selected metadata.
    """
    from toytree.cli._node_data import (
        portable_newick,
        publish,
        resolve_assignments,
        table_operations,
    )
    from toytree.cli._tree_transport import (
        read_tree_auto,
        resolve_input_arg,
    )
    from toytree.utils import ToytreeError

    prepared = prepare_set(args)
    has_metadata = metadata_requested(args)
    source = resolve_input_arg(args.input)
    data_source = args.table if args.table is not None else args.from_json
    if source == "-" and str(data_source) == "-":
        raise ToytreeError(
            "Tree and imported data cannot both read stdin; "
            "provide one file with -i or --table/--from-json"
        )
    tree = read_tree_auto(source, internal_labels=args.internal_labels)
    if args.table is not None:
        if args.table_query_regex:
            from toytree.data._src.load_data import apply_operations

            operations = table_operations(tree, args)
            tree = apply_operations(
                tree, [dict(feature=f, data=m) for f, m in operations]
            )
        else:
            tree = tree.load_data(
                sys.stdin if str(args.table) == "-" else args.table,
                format="table",
                separator=prepared["separator"],
                query_column=args.table_query_column,
                headers=args.table_headers,
                column_dtypes=prepared["column_dtypes"],
                missing=args.table_missing,
                replace=args.replace,
                allow_unmatched=args.table_allow_unmatched,
            )
    elif args.from_json is not None:
        tree = tree.load_data(
            sys.stdin if str(args.from_json) == "-" else args.from_json, format="json"
        )
    else:
        mapping = resolve_assignments(tree, prepared["pairs"])
        if args.inherit:
            inherited = {}
            for idx in sorted(mapping, reverse=True):
                inherited[idx] = mapping[idx]
                for node in tree[idx].iter_descendants():
                    inherited[node.idx] = mapping[idx]
            mapping = inherited
        if args.default is not None:
            default = prepared["default"]
            mapping = {n.idx: mapping.get(n.idx, default) for n in tree}
        if not mapping and not has_metadata:
            raise ToytreeError("provide assignments, --default, or metadata edits")
        if not mapping and args.feature not in tree.features:
            raise ToytreeError(
                f"Cannot edit metadata for unknown feature {args.feature!r}"
            )
        metadata = _patched_metadata(tree, args, prepared) if has_metadata else None
        tree.set_node_data(
            args.feature,
            mapping,
            metadata=metadata,
            inplace=True,
            metadata_mode="replace"
            if args.clear_metadata or args.remove_note
            else "update",
        )
    text = portable_newick(tree)
    if args.validate_only:
        print(
            "Validated node data, metadata, and portable serialization; "
            "no tree written.",
            file=sys.stderr,
        )
        return
    publish(text, args.output)
