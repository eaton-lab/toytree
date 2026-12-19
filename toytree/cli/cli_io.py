#!/usr/bin/env python

"""Runtime implementation for the `io` CLI command."""

from __future__ import annotations

import math
from copy import copy
from pathlib import Path

from ._io_cli import EXPORT_DEFAULTS


def _is_nexus_output(args) -> bool:
    """Return True when output should be serialized as Nexus text."""
    if args.nexus:
        return True
    return args.output is not None and Path(args.output).suffix.lower() in {
        ".nex",
        ".nexus",
    }


def _prepare_export(args):
    """Validate independent options before reading a tree or choosing features."""
    from toytree.io.src.trees.writer import get_float_formatter
    from toytree.utils import ToytreeError

    args = copy(args)
    # Suppressed parser defaults distinguish explicit export options from defaults.
    explicit_labels = getattr(args, "output_internal_labels", None)
    explicit_metadata = getattr(args, "include_metadata", None)
    for key, default in EXPORT_DEFAULTS.items():
        if not hasattr(args, key):
            setattr(args, key, default)
    if args.exclude_features and explicit_metadata is True:
        raise ToytreeError("--exclude-features cannot be used with --include-metadata.")
    if args.exclude_features:
        args.include_metadata = False
    if str(args.output) == "-":
        args.output = None
    nexus_out = _is_nexus_output(args)
    omitted = {"support"} if args.no_support else set()
    if args.no_lengths:
        omitted.add("dist")
    if explicit_labels in omitted:
        raise ToytreeError(
            f"--output-internal-labels {explicit_labels} conflicts with "
            "the requested omission."
        )
    if args.write_single_feature in omitted:
        raise ToytreeError(
            f"--write-single-feature {args.write_single_feature} conflicts with "
            "the requested omission."
        )
    if args.write_single_feature is not None:
        if nexus_out:
            raise ToytreeError(
                "--write-single-feature is not supported for Nexus output."
            )
    if args.features_pack in {args.features_delim, args.features_assignment}:
        raise ToytreeError(
            "--features-pack cannot match --features-delim or "
            f"--features-assignment: {args.features_pack!r}"
        )

    if args.index is not None and args.index < 0:
        raise ToytreeError(
            f"--index {args.index} is out of range; use a nonnegative index."
        )
    for delim_key, assignment_key, delim_flag, assignment_flag in (
        (
            "in_feature_delim",
            "in_feature_assignment",
            "--in-feature-delim",
            "--in-feature-assignment",
        ),
        (
            "features_delim",
            "features_assignment",
            "--features-delim",
            "--features-assignment",
        ),
    ):
        delim, assignment = getattr(args, delim_key), getattr(args, assignment_key)
        if not delim or not assignment:
            raise ToytreeError(f"{delim_flag} and {assignment_flag} must be nonempty.")
        if delim == assignment:
            raise ToytreeError(f"{delim_flag} must differ from {assignment_flag}.")
    if not args.features_pack:
        raise ToytreeError("--features-pack must be nonempty.")
    get_float_formatter(args.features_formatter, "features_formatter")
    if args.output is not None:
        path = Path(args.output)
        if not path.parent.is_dir() or (path.exists() and not path.is_file()):
            raise ToytreeError(f"Invalid output destination: {path}")
    return args, explicit_labels, nexus_out


def _export_settings(tree, args, explicit_labels, nexus_out):
    """Choose retained features and reject tree-dependent data loss."""
    from toytree.utils import ToytreeError

    labels = (
        explicit_labels
        if explicit_labels is not None
        else (None if args.no_support else "support")
    )
    features = set(tree.features) - {"name", "dist", "height", "support"}
    # When another feature occupies the internal-label slot, retain support
    # in annotations unless the user explicitly omits it or all comments.
    if labels != "support" and not args.no_support:
        features.add("support")
    write_kwargs = {
        "internal_labels": labels,
        "features_prefix": args.features_prefix,
        "features_delim": args.features_delim,
        "features_assignment": args.features_assignment,
        "features_pack": args.features_pack,
        "features_formatter": args.features_formatter,
        "nexus": nexus_out,
        "include_metadata": args.include_metadata,
    }
    if args.write_single_feature is not None:
        write_kwargs["write_single_feature"] = args.write_single_feature

    # Plain Newick retains the selected labels and branch lengths.
    if args.exclude_features:
        features = set()
    if args.no_lengths:
        # Without a length, Newick has no edge-comment position. Keep the
        # writer's ownership guarantees instead of silently dropping features.
        edge_annotations = features & set(tree.edge_features)
        tip_support = (
            args.include_metadata
            and not args.no_support
            and any(not math.isnan(n.support) for n in tree[: tree.ntips])
        )
        if edge_annotations or tip_support:
            raise ToytreeError(
                "--no-lengths cannot retain edge annotations without branch "
                "lengths. Use -x -l for plain Newick retaining internal support, "
                "or -x -s -l for topology only."
            )
        write_kwargs["dist_formatter"] = None

    return features, write_kwargs


def run_io(args) -> None:
    """Read one tree, validate its export, and publish complete serialized text."""
    from toytree.cli._tree_transport import (
        read_tree_auto,
        resolve_input_arg,
        write_tree_output,
    )

    args, explicit_labels, nexus_out = _prepare_export(args)
    input_arg = resolve_input_arg(args.input)

    tree = read_tree_auto(
        input_arg,
        internal_labels=args.internal_labels,
        feature_prefix=args.in_feature_prefix,
        feature_delim=args.in_feature_delim,
        feature_assignment=args.in_feature_assignment,
        feature_unpack=args.in_feature_unpack,
        tree_index=args.index,
    )

    features, write_kwargs = _export_settings(tree, args, explicit_labels, nexus_out)
    write_tree_output(
        tree,
        output=args.output,
        features=features,
        newick_write_kwargs=write_kwargs,
    )
