"""Validate two-tree comparisons and atomically publish complete results."""

from __future__ import annotations

import json
import math
import re

from ._distance_cli import DEFAULT_MAX_QUARTETS, METRICS, list_metrics


def _validate_options(args):
    """Reject ineffective options and invalid text formats before reading trees."""
    if args.tree2 is None:
        raise ValueError("a second tree is required; use -j/--tree2 PATH.")
    quartet = args.metric in {"quartet", "quartet-all"}
    if args.normalize and not METRICS[args.metric]["normalization"]:
        raise ValueError(f"--normalize is not supported for {args.metric}.")
    if args.similarity and not quartet:
        raise ValueError("--similarity requires quartet or quartet-all.")
    if args.quartet_metric is not None and args.metric != "quartet":
        raise ValueError("--quartet-metric requires -m quartet.")
    if args.max_quartets is not None and not quartet:
        raise ValueError("--max-quartets requires quartet or quartet-all.")
    if not args.json:
        if not re.fullmatch(r"%[-+ #0]*\d*(?:\.\d+)?[eEfFgG]", args.float_format):
            raise ValueError(
                "--float-format must be a single-number printf format, e.g. %.6g."
            )
        try:
            args.float_format % 1.25
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValueError("invalid --float-format.") from exc


def _result_number(value, *, quartet=False):
    """Keep undefined quartet scores missing; reject other nonfinite results."""
    value = float(value)
    if math.isinf(value) or (math.isnan(value) and not quartet):
        raise ValueError(
            "distance calculation returned an unexpected nonfinite result."
        )
    return value


def run_distance(args):
    """Compute the selected public metric, serialize it, then publish once."""
    from toytree.cli._publication import publish, validate_destination

    validate_destination(args.output)
    # Discovery must work without importing numerical or plotting libraries.
    if args.list:
        publish(list_metrics(args.json), args.output)
        return
    _validate_options(args)
    from toytree.cli._tree_transport import read_tree_auto, resolve_input_arg

    first = resolve_input_arg(args.tree1)
    if first == "-" and args.tree2 == "-":
        raise ValueError("only one of --tree1/--tree2 can read stdin.")
    import toytree.distance as distance
    from toytree.distance._src._validation import validate_pair

    tree1, tree2 = read_tree_auto(first), read_tree_auto(args.tree2)
    validate_pair(tree1, tree2)
    quartet = args.metric in {"quartet", "quartet-all"}
    if quartet:
        count = math.comb(tree1.ntips, 4) if tree1.ntips >= 4 else 0
        limit = DEFAULT_MAX_QUARTETS if args.max_quartets is None else args.max_quartets
        if count > limit:
            raise ValueError(
                f"comparison requires {count:,} quartets; limit is {limit:,}. "
                f"Raise --max-quartets to at least {count} to run it explicitly."
            )
    method = getattr(distance, METRICS[args.metric]["method"])
    if args.metric == "quartet-all":
        series = method(tree1, tree2, similarity=args.similarity)
        values = {str(k): _result_number(v, quartet=True) for k, v in series.items()}
        record = {
            "metric": args.metric,
            "similarity": args.similarity,
            "values": {
                k: (
                    int(v)
                    if k in {"Q", "S", "D", "U", "R1", "R2", "N"}
                    else None
                    if math.isnan(v)
                    else v
                )
                for k, v in values.items()
            },
        }
        text = (
            None
            if args.json
            else "\n".join(f"{k}\t{args.float_format % v}" for k, v in values.items())
        )
    else:
        if args.metric == "quartet":
            name = args.quartet_metric or "symmetric_difference"
            value = method(tree1, tree2, metric=name, similarity=args.similarity)
            record = {
                "metric": args.metric,
                "quartet_metric": name,
                "similarity": args.similarity,
            }
        else:
            kwargs = (
                {} if args.metric == "branch-score" else {"normalize": args.normalize}
            )
            value = method(tree1, tree2, **kwargs)
            record = {"metric": args.metric, "normalize": args.normalize}
        value = _result_number(value, quartet=quartet)
        record["value"] = None if math.isnan(value) else value
        text = None if args.json else args.float_format % value
    if args.json:
        text = json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False)
    publish(text + "\n", args.output)
