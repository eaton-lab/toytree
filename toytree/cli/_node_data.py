"""CLI publication and compatibility imports for shared data helpers."""

import os  # noqa: F401 -- retained for existing publication failure hooks
import sys
from ._publication import publish  # noqa: F401

from toytree.data._src.interchange import (  # noqa: F401
    BUILTINS,
    DTYPES,
    READ_ONLY,
    export_record,
    identity,
    import_record,
    infer_column,
    load_json,
    parse_value,
    resolve_assignments,
    resolve_query,
    selected_features,
    selected_nodes,
    unique_object,
    valid_feature,
)
from toytree.utils import ToytreeError


def portable_newick(tree):
    """Validate and serialize all stored features using the portable writer."""
    orphaned = set(tree.feature_metadata) - set(tree.features)
    if orphaned:
        raise ToytreeError(
            "Cannot serialize metadata without stored feature attributes: "
            f"{sorted(orphaned)}. Retain an explicit null value or clear its metadata."
        )
    return (
        tree.write(features=set(tree.features) - READ_ONLY, include_metadata=True)
        + "\n"
    )




def read_text(path):
    """CLI '-' selects stdin; Python loading takes explicit file-like objects."""
    from toytree.data._src.interchange import read_text as read

    return read(sys.stdin if str(path) == "-" else path)


def table_operations(tree, args):
    """Compatibility adapter from the historical CLI namespace."""
    from toytree.data._src.interchange import table_operations as prepare

    return prepare(
        tree,
        sys.stdin if str(args.table) == "-" else args.table,
        separator=args.table_sep,
        query_column=args.table_query_column,
        headers=args.table_headers,
        column_dtypes=args.column_dtypes,
        missing=args.table_missing,
        replace=args.replace,
        query_regex=args.table_query_regex,
        allow_unmatched=args.table_allow_unmatched,
    )
