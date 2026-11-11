#!/usr/bin/env python

"""Runtime handler for the text-tree view CLI."""

from __future__ import annotations

import os
import sys
import warnings


def _check_encoding(text, stream):
    """Reject unencodable previews before publishing any output."""
    encoding = getattr(stream, "encoding", None) or "utf-8"
    try:
        text.encode(encoding)
    except UnicodeEncodeError as exc:
        raise ValueError(
            f"Preview cannot be encoded as {encoding}; save with -o preview.txt "
            "for UTF-8, or use --ascii and ASCII labels."
        ) from exc


def _terminal_width(stream):
    """Use the actual preview terminal, never an unrelated stdout terminal."""
    if stream is not None and stream.isatty():
        try:
            return max(2, os.get_terminal_size(stream.fileno()).columns)
        except (OSError, ValueError):
            pass
    return None


def run_view(args):
    """Render and serialize fully before publishing a preview and optional tree."""
    from toytree.cli._node_data import portable_newick, publish
    from toytree.cli._tree_transport import (
        read_tree_auto,
        resolve_input_arg,
    )
    from toytree.cli._view import prepare_view
    from toytree.utils.src.ascii_unicode import get_ascii_or_unicode
    from toytree.utils.src.terminal_text import safe_text

    formats = prepare_view(args)
    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    preview_stream = (
        None
        if args.output not in (None, "-")
        else sys.stderr
        if args.pass_through
        else sys.stdout
    )
    width = args.width if args.width is not None else _terminal_width(preview_stream)
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter("always")
        preview = (
            get_ascii_or_unicode(
                tree,
                width=width,
                tip_labels=args.tip_labels,
                charset=args.charset,
                use_edge_lengths=args.use_edge_lengths,
                heavy=args.heavy,
                heavier=args.heavier,
                ladderize=args.ladderize,
                features=args.features,
                feature_formats=formats,
                tip_labels_format=args.tip_labels_format,
                missing=args.missing,
                highlight_nodes=args.highlight_nodes,
            )
            + "\n"
        )
    if preview_stream is not None:
        _check_encoding(preview, preview_stream)
    else:
        preview.encode("utf-8")
    payload = None
    if args.pass_through:
        payload = portable_newick(tree)
        _check_encoding(payload, sys.stdout)
    if preview_stream is sys.stderr:
        preview_stream.write(preview)
        preview_stream.flush()
    else:
        publish(preview, args.output)
    for notice in notices:
        print(f"Warning: {safe_text(notice.message)}", file=sys.stderr)
    if payload is not None:
        publish(payload, None)
    return 0
