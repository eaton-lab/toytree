"""Runtime implementation for the consensus CLI command."""

from __future__ import annotations

import sys


def _read_multitree_text(input_arg):
    """Read UTF-8 trees through the public parser's path/URL/text conventions."""
    from toytree.cli._tree_transport import resolve_input_arg

    input_arg = resolve_input_arg(input_arg)
    if input_arg == "-":
        data = sys.stdin.buffer.read()
        if data.startswith(b"TOYTREE_BIN_"):
            raise ValueError(
                "Binary CLI transport has been removed; use metadata-preserving Newick."
            )
        if not data:
            raise ValueError("no data received on stdin.")
        return data.decode("utf-8")
    return input_arg


def _parse_multitree_text(text, internal_labels=None):
    """Use the public multi-tree parser, including NEXUS translation/metadata."""
    from toytree import mtree

    return mtree(text, internal_labels=internal_labels)


def run_consensus(args):
    """Validate options, infer/map once, then publish a complete portable tree."""
    from toytree.cli._tree_transport import read_tree_auto, resolve_input_arg

    if args.target is not None and args.min_freq is not None:
        raise ValueError("--min-freq cannot be used with --target.")
    if args.ultrametric and args.target is None:
        raise ValueError("--ultrametric requires --target with a rooted tree.")
    if args.conditional and (
        args.ultrametric or not (args.features or args.edge_features)
    ):
        raise ValueError("--conditional requires edge features and unrooted mapping.")
    from toytree.cli._publication import publish, validate_destination

    validate_destination(args.output)
    for features in (args.features, args.edge_features):
        if features is not None and any(
            not isinstance(i, str) or not i.strip() for i in features
        ):
            raise ValueError("feature names must be nonempty strings.")
    input_arg = resolve_input_arg(args.input)
    if args.target == "-" and input_arg == "-":
        raise ValueError("source trees and --target cannot both read stdin.")
    from toytree.cli._node_data import portable_newick
    from toytree.infer import consensus_features, consensus_tree

    mtree = _parse_multitree_text(
        _read_multitree_text(input_arg),
        internal_labels=args.internal_labels,
    )
    if args.conditional:
        # Account for custom edge ownership even when entered through --features.
        from toytree.infer.src.trees.consensus import _resolve_mapping_features

        _, edges = _resolve_mapping_features(
            mtree.treelist, args.features, args.edge_features, warn=False
        )
        if not edges:
            raise ValueError("--conditional requires at least one edge feature.")
    target = (
        read_tree_auto(args.target, internal_labels=args.internal_labels)
        if args.target is not None
        else consensus_tree(
            mtree, min_freq=0.0 if args.min_freq is None else args.min_freq
        )
    )
    if args.target is not None or args.features or args.edge_features:
        target = consensus_features(
            target,
            mtree,
            features=args.features,
            edge_features=args.edge_features,
            ultrametric=args.ultrametric,
            conditional=args.conditional,
        )
    payload = portable_newick(target)
    publish(payload, args.output)
    if args.stats:
        count = sum(not n.is_leaf() and not n.is_root() for n in target)
        action = "mapped" if args.target is not None else "inferred"
        unit = "clades" if args.ultrametric else "splits"
        print(
            f"consensus: {mtree.ntrees} source trees, {target.ntips} tips, "
            f"{count} internal {unit} ({action}).",
            file=sys.stderr,
        )
