"""Runtime implementation for the `prune` CLI command."""

import sys


def run_prune(args):
    """Resolve one selection mode, edit through the API, and publish atomically."""
    if sum(bool(value) for value in (args.nodes, args.drop, args.clade)) != 1:
        raise ValueError("prune requires exactly one of --nodes, --drop, or --clade")
    if args.clade and (args.require_root or args.not_preserve_dists):
        raise ValueError(
            "--clade cannot be combined with --require-root or --not-preserve-dists"
        )

    from toytree.cli._publication import publish, validate_destination
    from toytree.cli._selectors import validate_selectors

    validate_destination(args.output)
    validate_selectors(args.nodes or args.drop or args.clade or [])

    from toytree.data._src.interchange import selected_nodes

    from ._node_data import portable_newick
    from ._tree_transport import read_tree_auto, resolve_input_arg

    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    nodes = selected_nodes(tree, args.nodes or args.drop or args.clade)
    if args.clade:
        result = tree.mod.extract_subtree(*nodes, include_stem=args.include_stem)
    else:
        if args.drop:
            if any(not node.is_leaf() or node.is_root() for node in nodes):
                raise ValueError(
                    "--drop accepts tips only; "
                    "internal nodes and the root cannot be selected"
                )
            dropped = set(nodes)
            nodes = [node for node in tree[: tree.ntips] if node not in dropped]
            if not nodes:
                raise ValueError("Cannot drop all tips from the tree.")
        result = tree.mod.prune(
            *nodes,
            preserve_dists=not args.not_preserve_dists,
            require_root=args.require_root,
            include_stem=args.include_stem,
        )
    payload = portable_newick(result)
    publish(payload, args.output)
    if args.stats:
        print(
            f"Tips: {tree.ntips} -> {result.ntips}; "
            f"nodes: {tree.nnodes} -> {result.nnodes}.",
            file=sys.stderr,
        )
