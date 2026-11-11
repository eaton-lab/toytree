#!/usr/bin/env python
"""Inspect node values and scientific metadata or export lossless records."""

import json


def _metadata_rows(tree, nodes, features):
    """Compatibility wrapper for the shared structured inspector."""
    from toytree.data._src.inspection import metadata_rows

    return metadata_rows(tree, nodes, features)


def run_get_node_data(args):
    """Return stable indexed values, feature summaries, or typed JSON.

    Metadata counts distinguish existing attributes (present), missing values
    within those attributes (missing), and nonexistent attributes (absent).
    JSON always preserves original values; presentation flags cannot round them.
    """
    from ._node_data_validation import prepare_get

    prepare_get(args)

    import pandas as pd

    from toytree.cli._node_data import (
        export_record,
        publish,
        selected_features,
        selected_nodes,
    )
    from toytree.cli._tree_transport import read_tree_auto, resolve_input_arg

    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    nodes = selected_nodes(tree, args.nodes, args.tips_only)
    features = selected_features(tree, args.features)
    if args.json:
        record = export_record(tree, nodes, features, args.metadata)
        publish(
            json.dumps(record, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
            args.output,
        )
        return
    if args.metadata:
        data = tree.get_node_data(features, view="metadata", nodes=nodes)
        for column in ("state_labels", "notes"):
            data[column] = data[column].map(repr)
    elif args.long:
        data = tree.get_node_data(features, view="long", nodes=nodes)
    else:
        # Object dtype prevents large integers with sparse entries becoming floats.
        data = pd.DataFrame(
            {f: [getattr(n, f, None) for n in nodes] for f in features},
            index=[n.idx for n in nodes],
            dtype=object,
        )
        if args.index_by_name:
            data.index = [n.name if n.name.strip() else n.idx for n in nodes]
    if args.missing is not None or args.float_format is not None:
        import numpy as np

        from toytree.data._src.metadata import is_missing_scalar

        def display(value):
            if args.missing is not None and is_missing_scalar(value):
                return args.missing
            if args.float_format is not None and isinstance(
                value, (float, np.floating)
            ):
                return args.float_format % value
            return value

        # Rebuild with object dtype: Series.map can coerce sparse large integers.
        data = pd.DataFrame(
            {column: [display(v) for v in data[column]] for column in data.columns},
            index=data.index,
            dtype=object,
        )
    if args.human_readable or args.metadata:
        text = data.to_string(index=not args.long) + "\n"
    else:
        text = data.to_csv(sep=args.separator, index=not args.long)
    publish(text, args.output)
