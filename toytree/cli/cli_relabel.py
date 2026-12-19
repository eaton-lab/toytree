#!/usr/bin/env python

"""Runtime implementation for the `relabel` CLI command."""

from __future__ import annotations

from typing import Callable


def _build_transform_fn(
    strip: str | None,
    stripleft: str | None,
    prepend: str | None,
    append: str | None,
) -> Callable[[str], str] | None:
    """Compose strip/stripleft transforms with optional prepend/append."""
    if strip is None and stripleft is None and prepend is None and append is None:
        return None

    def fn(name: str) -> str:
        out = name
        if strip is not None:
            out = out.strip(strip)
        if stripleft is not None:
            out = out.lstrip(stripleft)
        if prepend:
            out = f"{prepend}{out}"
        if append:
            out = f"{out}{append}"
        return out

    return fn


def run_relabel(args):
    """Run the `relabel` CLI command."""
    import sys

    if not any(
        getattr(args, key) is not None
        for key in ("imap", "delim", "strip", "stripleft", "prepend", "append")
    ) and not (args.italic or args.bold):
        raise ValueError(
            "relabel requires a renaming operation, e.g. --prepend, --imap, or --delim"
        )
    if args.delim is None and (
        args.delim_idxs is not None or args.delim_join is not None
    ):
        raise ValueError("--delim-idxs and --delim-join require --delim")
    if args.delim == "":
        raise ValueError("--delim must be nonempty")
    if args.allow_unmatched and args.imap is None:
        raise ValueError("--allow-unmatched requires --imap")

    from toytree.cli._publication import publish, validate_destination
    from toytree.cli._selectors import validate_selectors

    validate_destination(args.output)
    validate_selectors(args.nodes or [])

    from toytree.cli._node_data import portable_newick
    from toytree.cli._tree_transport import read_tree_auto, resolve_input_arg
    from toytree.data._src.interchange import selected_nodes

    mapping = args.imap
    if mapping is not None:
        from toytree.data._src.relabel import _coerce_imap_mapping

        mapping = _coerce_imap_mapping(mapping)
        # Empty names remain valid in mapping files; name: is their explicit
        # selector equivalent. Do not change the original mapping keys.
        validate_selectors([key if key else "name:" for key in mapping])

    tre = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    tips_only = args.tips_only is not False and not args.all_nodes
    nodes = selected_nodes(tre, args.nodes, tips_only=tips_only)
    if not nodes:
        raise ValueError(
            "No eligible nodes selected; use --all-nodes for internal nodes"
        )
    original = [n.name for n in tre]
    fn = _build_transform_fn(args.strip, args.stripleft, args.prepend, args.append)
    tre.relabel(
        queries=nodes,
        fn=fn,
        imap=mapping,
        delim=args.delim,
        delim_idxs=args.delim_idxs,
        delim_join="_" if args.delim_join is None else args.delim_join,
        italic=args.italic,
        bold=args.bold,
        tips_only=tips_only,
        inplace=True,
        strict=True,
        allow_unmatched=args.allow_unmatched,
        require_unique=args.require_unique,
    )
    payload = portable_newick(tre)
    publish(payload, args.output)
    if args.stats:
        changed = sum(n.name != original[n.idx] for n in tre)
        print(
            f"Selected nodes: {len(nodes)}; changed names: {changed}.", file=sys.stderr
        )
