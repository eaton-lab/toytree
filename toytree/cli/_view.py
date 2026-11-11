"""View discovery and instruction validation."""

CONTRACT = {
    "routing": {
        "default": "preview to stdout",
        "output": "UTF-8 preview file; '-' means stdout",
        "pass_through": "metadata-Newick to stdout; preview to stderr or output file",
        "conflicts": ["--pass-through with --output -"],
    },
    "dependencies": {
        "heavier": ["heavy or highlight_nodes"],
        "tip_labels_format": ["visible tip labels"],
        "feature_format": ["unique displayed feature"],
    },
    "width": {
        "minimum": 2,
        "maximum_cells": 1000000,
        "default": "preview terminal width, otherwise deterministic heuristic",
        "overflow": "warn without truncating labels or topology",
    },
    "formatting": {
        "syntax": "one-value Python brace format, e.g. {:.2f}; not printf",
        "missing": "absent and missing scalars bypass formatting",
        "value_validation": "format applicability is checked on nonmissing values",
    },
    "selection": {
        "queries": ["index", "idx:", "name:", "name", "~regex"],
        "combination": "union of selectors and predicate matches",
        "unmatched_query": "error",
        "empty_predicate_match": "valid",
        "root": "warning; no incoming branch",
    },
    "predicates": {
        "operators": ["=", "!=", "<", "<=", ">", ">="],
        "missing": "unquoted nan/null with = or !=",
        "values": "scalars; quoted strings or metadata-aware unquoted operands",
    },
    "validation": {
        "before_input": (
            "option dependencies, syntax, width, destinations " "and input-file aliases"
        ),
        "after_input": (
            "features, query matches, typed predicates, value formats "
            "and allocation size"
        ),
    },
    "publication": (
        "fully render, encode and serialize before atomic file replacement; "
        "preserve file mode"
    ),
    "input_protection": (
        "preview cannot replace its input file, " "including symlink/hardlink aliases"
    ),
    "nonmutation": "ladderizing, columns and highlighting affect only the preview",
}


def prepare_view(args):
    """Reject invalid instructions before reading a file, URL, or stdin."""
    from toytree.utils.src.view_validation import (
        parse_feature_predicate,
        validate_view_format,
    )

    from ._publication import validate_destination
    from ._selectors import validate_selectors

    if args.width is not None and (type(args.width) is not int or args.width < 2):
        raise ValueError("--width must be an integer greater than 1.")
    validate_destination(args.output)
    if args.pass_through and args.output == "-":
        raise ValueError(
            "--output - conflicts with --pass-through: both would use stdout."
        )
    if args.heavier and args.heavy is None and not args.highlight_nodes:
        raise ValueError("--heavier requires --heavy or --highlight-nodes.")
    features = args.features or []
    if len(features) != len(set(features)):
        raise ValueError("--features must contain unique feature columns.")
    validate_selectors(args.highlight_nodes or [])
    parse_feature_predicate(args.heavy)
    formats = {}
    for item in args.feature_format:
        key, sep, value = item.partition("=")
        if not sep or not key or key in formats:
            raise ValueError("--feature-format requires unique feature=fmt entries.")
        if key not in features:
            raise ValueError("--feature-format requires a displayed --features column.")
        validate_view_format(value)
        formats[key] = value
    if args.tip_labels_format is not None:
        if args.tip_labels is False or args.tip_labels is None:
            raise ValueError("--tip-labels-format requires visible tip labels.")
        validate_view_format(args.tip_labels_format)
    protect_view_input(args.input, args.output)
    return formats


def protect_view_input(source, output):
    """Prevent a preview replacing a tree, including filesystem aliases."""
    from ._publication import protect_input_file

    protect_input_file(
        source,
        output,
        tree_input=True,
        message=(
            "Preview output cannot overwrite the input tree; choose another -o path."
        ),
    )
