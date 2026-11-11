#!/usr/bin/env python

"""Runtime implementation for the `root` CLI command."""

from __future__ import annotations

import re
import sys
from pathlib import Path


def _apply_delim_map(
    labels: list[str],
    *,
    delim: str | None,
    delim_idxs: list[int] | None,
    delim_join: str,
) -> dict[str, str]:
    """Return gene->species mapping by delimiter parsing gene labels."""
    from toytree.utils import ToytreeError

    mapping: dict[str, str] = {}
    for name in labels:
        if delim is None:
            mapping[name] = name
            continue
        parts = re.split(delim, name)
        if delim_idxs:
            try:
                parts = [parts[i] for i in delim_idxs]
            except IndexError as exc:
                raise ToytreeError(
                    f"--delim-idxs has out-of-range index for label '{name}'."
                ) from exc
        species = delim_join.join(parts)
        if not species.strip():
            raise ToytreeError(
                f"delimiter mapping produced an empty species for {name!r}."
            )
        mapping[name] = species
    return mapping


def _load_imap(path: Path, sep: str) -> dict[str, str]:
    """Load 2-column gene->species mapping table from file."""
    import pandas as pd

    from toytree.utils import ToytreeError

    data = pd.read_csv(
        path,
        sep=sep,
        header=None,
        comment="#",
        dtype=str,
        keep_default_na=False,
    )
    if data.shape[1] < 2:
        raise ToytreeError("--imap must have at least two columns: gene and species.")
    if data.empty:
        raise ToytreeError("--imap did not contain usable gene/species rows.")
    mapping = {}
    for gene, species in data.iloc[:, :2].itertuples(index=False, name=None):
        if not gene.strip() or not species.strip():
            raise ToytreeError("--imap contains an empty gene or species label.")
        if gene in mapping and mapping[gene] != species:
            raise ToytreeError(f"--imap contains conflicting mappings for {gene!r}.")
        mapping[gene] = species
    return mapping


def _validate_mapping_options(args):
    """Reject ignored or conflicting mapping modifiers before reading input."""
    from toytree.utils import ToytreeError

    if hasattr(args, "imap_sep") and args.imap is None:
        raise ToytreeError("--imap-sep requires --imap.")
    if (
        hasattr(args, "delim_idxs") or hasattr(args, "delim_join")
    ) and args.delim is None:
        raise ToytreeError("--delim-idxs/--delim-join require --delim.")
    if args.delim == "":
        raise ToytreeError("--delim must be a nonempty regular expression.")


def run_root(args):
    """Root using a public method and preserve supported data on export."""
    from toytree.cli._tree_transport import (
        read_tree_auto,
        resolve_input_arg,
        write_tree_output,
    )
    from toytree.data._src.interchange import resolve_query
    from toytree.mod._src._rooting_validation import edge_features, score_names
    from toytree.mod._src._validation import finite_nonnegative
    from toytree.utils import ToytreeError

    if getattr(args, "list", False) or getattr(args, "json", False):
        raise ToytreeError(
            "--list/--json are overview options; omit the rooting method."
        )
    if args.output is not None and str(args.output) != "-":
        path = Path(args.output)
        if not path.parent.is_dir() or (path.exists() and not path.is_file()):
            raise ToytreeError(f"Invalid output destination: {path}")
    for query in getattr(args, "nodes", None) or []:
        if query.startswith("~"):
            re.compile(query[1:])
    if args.method == "outgroup" and args.root_dist is not None:
        finite_nonnegative(args.root_dist, "--root-dist")
    if args.method == "mad":
        finite_nonnegative(args.min_dist, "--min-dist", positive=True)
    if args.method in {"mad", "dlc"}:
        score_names(args.method.upper(), args.prefix)
        if not args.store_scores and (
            args.prefix is not None or args.overwrite_features
        ):
            raise ToytreeError("--prefix/--overwrite-features require --store-scores.")
    if args.method == "dlc":
        _validate_mapping_options(args)
        for label in ("duplications", "losses", "coalescences"):
            finite_nonnegative(getattr(args, "weight_" + label), "--weight-" + label)
        if args.delim is not None:
            re.compile(args.delim)
        if args.imap is not None:
            if str(args.imap) == "-":
                raise ToytreeError(
                    "--imap requires a file path; stdin is reserved for trees."
                )
            if not getattr(args, "imap_sep", "\t"):
                raise ToytreeError("--imap-sep must be nonempty.")
            re.compile(getattr(args, "imap_sep", "\t"))
    source = resolve_input_arg(args.input)
    if args.method == "dlc" and source == args.species_tree == "-":
        raise ToytreeError("gene and species trees cannot both read stdin.")
    tree = read_tree_auto(source, internal_labels=args.internal_labels)
    # Register before any method starts, including unrooting and search steps.
    tree.edge_features |= edge_features(tree, args.edge_features)
    nodes = sorted(
        {
            node
            for query in (getattr(args, "nodes", None) or [])
            for node in resolve_query(tree, query)
        },
        key=lambda node: node.idx,
    )
    if args.method in {"outgroup", "mad"} and nodes:
        from toytree.mod._src.root_unroot import Rooter

        if tree.treenode in nodes or Rooter(tree, *nodes).node.is_root():
            raise ToytreeError("Select a valid rooting edge rather than the root node.")
    stats = None
    if args.method == "outgroup":
        tree = tree.root(*nodes, root_dist=args.root_dist)
    elif args.method == "midpoint":
        tree = tree.mod.root_on_midpoint()
    elif args.method == "unroot":
        tree = tree.unroot()
    elif args.method == "mad":
        tree, stats = tree.mod.root_on_minimal_ancestor_deviation(
            *nodes,
            return_stats=True,
            min_dist=args.min_dist,
            store_scores=args.store_scores,
            prefix=args.prefix,
            overwrite_features=args.overwrite_features,
        )
    elif args.method == "dlc":
        species = read_tree_auto(args.species_tree)
        if args.imap is not None:
            imap = _load_imap(args.imap, getattr(args, "imap_sep", "\t"))
        else:
            imap = _apply_delim_map(
                tree.get_tip_labels(),
                delim=args.delim,
                delim_idxs=getattr(args, "delim_idxs", None),
                delim_join=getattr(args, "delim_join", "_"),
            )
        tree, result = tree.mod.root_on_minimal_dlc(
            species,
            imap=imap,
            return_stats=True,
            store_scores=args.store_scores,
            prefix=args.prefix,
            overwrite_features=args.overwrite_features,
            weight_duplications=args.weight_duplications,
            weight_losses=args.weight_losses,
            weight_coalescences=args.weight_coalescences,
        )
        stats = {
            key: result[key]
            for key in (
                "best_edge_idx",
                "best_score",
                "n_candidates",
                "n_tied_best",
            )
        }
    else:
        raise ToytreeError(f"Unknown rooting method: {args.method}")

    write_tree_output(
        tree,
        output=args.output,
    )
    if stats is not None and args.stats:
        for key, value in stats.items():
            print(f"{key}={value}", file=sys.stderr)
