"""Collapse selected branches through the public modification API."""

import sys


def run_collapse(args):
    """Validate, edit, serialize completely, then atomically publish one tree."""
    if not args.nodes and args.min_support is None and args.min_dist is None:
        raise ValueError(
            "collapse requires --nodes, --min-support, or --min-dist; "
            "see toytree collapse --help"
        )

    from toytree.cli._publication import publish, validate_destination
    from toytree.cli._selectors import validate_selectors

    validate_destination(args.output)
    validate_selectors(args.nodes or [])

    from toytree.data._src.interchange import selected_nodes

    from ._node_data import portable_newick
    from ._tree_transport import read_tree_auto, resolve_input_arg

    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    nodes = selected_nodes(tree, args.nodes) if args.nodes else []
    if any(node.is_leaf() or node.is_root() for node in nodes):
        raise ValueError(
            "--nodes must select non-root internal nodes only; "
            "tips and the root cannot be collapsed"
        )
    result = tree.mod.collapse_nodes(
        *nodes,
        min_support=args.min_support,
        min_dist=args.min_dist,
    )
    payload = portable_newick(result)
    publish(payload, args.output)
    if args.stats:
        print(
            f"Collapsed {tree.nnodes - result.nnodes} internal nodes.", file=sys.stderr
        )
