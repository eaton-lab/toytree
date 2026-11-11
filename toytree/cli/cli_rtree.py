"""Runtime implementation for the nested ``rtree`` CLI commands."""

from __future__ import annotations

import sys
from pathlib import Path

from ._rtree_cli import FUNCTIONS


def run_rtree(args) -> None:
    """Run one public simulation and serialize it before publishing output."""
    from toytree import rtree
    from toytree.cli._tree_transport import write_tree_output
    from toytree.utils import ToytreeError

    if getattr(args, "list", False) or getattr(args, "json", False):
        raise ToytreeError(
            "--list/--json are overview options; omit the simulation method"
        )
    if args.output is not None and str(args.output) != "-":
        path = Path(args.output)
        if not path.parent.is_dir() or (path.exists() and not path.is_file()):
            raise ToytreeError(f"Invalid output destination: {path}")
    function = getattr(rtree, FUNCTIONS[args.method])
    kwargs = {
        key: getattr(args, key) for key in args._rtree_parameters if hasattr(args, key)
    }
    if args.method == "simulate-branch-rates":
        from toytree.cli._tree_transport import read_tree_auto, resolve_input_arg

        kwargs["model"] = kwargs["model"].replace("-", "_")
        from toytree.rtree._src._utils import get_rng
        from toytree.rtree._src.rates import (
            rate_feature_names,
            validate_rate_parameters,
        )

        validate_rate_parameters(
            **{
                key: value
                for key, value in kwargs.items()
                if key
                in {"model", "mean_rate", "sigma", "category_rates", "category_weights"}
            }
        )
        rate_feature_names(kwargs.get("prefix"))
        get_rng(kwargs.get("seed"))
        kwargs["tree"] = read_tree_auto(
            resolve_input_arg(args.input),
            internal_labels=args.internal_labels,
        )
    tree = function(**kwargs)
    if args.method == "bd-process":
        result = tree
        tree = result.complete_tree if args.complete else result.reconstructed_tree
        if tree is None:
            raise ToytreeError(
                "the process ended with no reconstructed extant tree; "
                "use --complete to write the extinct history."
            )
    write_tree_output(
        tree,
        output=args.output,
    )
    if args.method == "bd-process":
        if args.stats:
            for key in (
                "elapsed_time",
                "births",
                "deaths",
                "events",
                "attempted_events",
                "restarts",
                "extant_tips",
                "extinct_tips",
                "stop_reason",
                "start",
            ):
                print(f"{key}={getattr(result, key)}", file=sys.stderr)
