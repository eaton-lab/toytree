#!/usr/bin/env python
"""Runtime validation, fitting, and publication for ultrametric trees."""

import json
import math
import sys
from contextlib import ExitStack
from pathlib import Path

from ._publication import publish, staged_file
from ._ultrametric_cli import DEFAULTS, METHODS, list_methods
from .subparsers import NEGATIVE_CAL_QUERY_PREFIX


def _jsonify_value(value):
    """Normalize public diagnostics, using null for nonfinite/missing values."""
    if hasattr(value, "tolist"):
        value = value.tolist()
    elif hasattr(value, "item"):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, (list, tuple)):
        return [_jsonify_value(i) for i in value]
    if isinstance(value, dict):
        return {str(k): _jsonify_value(v) for k, v in value.items()}
    return value


def _parse_calibration_value(text):
    """Parse a finite nonnegative age or ordered interval."""
    import re

    text = text.strip()
    number = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
    match = re.fullmatch(rf"({number})\s*-\s*({number})", text)
    values = tuple(map(float, match.groups())) if match else (float(text),)
    if not all(math.isfinite(v) and v >= 0 for v in values):
        raise ValueError("calibration ages must be finite and non-negative.")
    if len(values) == 2 and values[0] > values[1]:
        raise ValueError("calibration minimum cannot exceed its maximum.")
    return values if match else values[0]


def _parse_calibrations(tree, items):
    """Resolve each entry once, rejecting duplicate or ambiguous nodes."""
    from toytree.mod._src.penalized_pseudolikelihood.utils import (
        _normalize_calibrations,
    )

    from ._node_data import resolve_query

    calibrations = {}
    for item in items or []:
        if "=" not in item:
            raise ValueError("calibration must be query=age or query=min-max.")
        query, value = (i.strip() for i in item.split("=", 1))
        if query.startswith(NEGATIVE_CAL_QUERY_PREFIX):
            query = "-" + query.removeprefix(NEGATIVE_CAL_QUERY_PREFIX)
        if not query or not value:
            raise ValueError(f"invalid calibration entry: {item!r}")
        nodes = resolve_query(tree, query)
        if len(nodes) != 1:
            raise ValueError(
                f"calibration {query!r} must match exactly one internal node."
            )
        node = nodes[0]
        if node.is_leaf():
            raise ValueError(
                "tip calibrations are not supported; tips must be contemporaneous."
            )
        if node.idx in calibrations:
            raise ValueError(f"multiple calibrations resolve to node {node.idx}.")
        calibrations[node.idx] = _parse_calibration_value(value)
    return _normalize_calibrations(tree, calibrations)


def _validate_options(args):
    """Reject invalid controls before reading input or loading science modules."""
    if args.json and not args.list:
        raise ValueError(
            "--json now requires --list; use --report path for fitting results."
        )
    if args.list:
        return
    controls = [
        key
        for key in (*DEFAULTS, "nstarts", "ncat", "lam", "calibrations", "report")
        if getattr(args, key) is not None
    ]
    if args.method == "extend" and controls:
        raise ValueError(
            "--method extend does not accept "
            + ", ".join("--" + k.replace("_", "-") for k in controls)
        )
    if args.method == "clock" and args.max_refine is not None:
        raise ValueError("--max-refine is unavailable for the profiled clock solver.")
    if args.method == "discrete" and args.ncat is None:
        raise ValueError("--ncat is required with --method discrete.")
    if args.method != "discrete" and args.ncat is not None:
        raise ValueError("--ncat is only valid with --method discrete.")
    penalized = args.method in {"relaxed", "uncorrelated_lognormal", "correlated"}
    if penalized and args.lam is None:
        raise ValueError("--lam is required for this method.")
    if not penalized and args.lam is not None:
        raise ValueError("--lam is only valid for penalized models.")
    if args.lam is not None and (not math.isfinite(args.lam) or args.lam <= 0):
        raise ValueError("--lam must be finite and positive.")
    for key in (*DEFAULTS, "nstarts", "ncat"):
        value = getattr(args, key)
        minimum = 0 if key in {"seed", "max_refine"} else 1
        if value is not None and value < minimum:
            raise ValueError(
                f"--{key.replace('_', '-')} must be "
                f"{'positive' if minimum else 'non-negative'}."
            )


def _validate_destinations(args):
    """Check path conflicts and obvious destination errors before fitting."""
    paths = []
    for key in ("report", "output"):
        value = getattr(args, key)
        if value is None or (key == "output" and str(value) == "-"):
            continue
        if str(value) == "-":
            raise ValueError(
                "--report requires a file path; stdout is reserved for the tree."
            )
        path = Path(value)
        if not path.parent.is_dir() or (path.exists() and not path.is_file()):
            raise ValueError(f"Invalid {key} destination: {path}")
        paths.append(path)
    if args.report:
        report = Path(args.report).resolve()
        for value in (args.output, args.input):
            if value is None or str(value) == "-":
                continue
            # Inputs may be long inline Newick, URLs, or file paths.
            try:
                other = Path(value)
                same = other.resolve() == report or (
                    other.exists() and report.exists() and other.samefile(report)
                )
            except (OSError, ValueError):
                same = False
            if same:
                raise ValueError(
                    "Report destination must differ from tree input and output."
                )
    # Verify actual directory write access without replacing destinations.
    for path in paths:
        with staged_file("", path):
            pass


def run_make_ultrametric(args):
    """Validate, transform or fit once, then publish complete outputs."""
    _validate_options(args)
    if args.list:
        publish(list_methods(args.json), args.output)
        return
    _validate_destinations(args)
    import toytree
    from toytree.utils import ToytreeError

    from ._node_data import portable_newick
    from ._tree_transport import read_tree_auto, resolve_input_arg

    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    calibrations = _parse_calibrations(tree, args.calibrations)
    report_text = None
    failure = None
    if args.method == "extend":
        original = [node.dist for node in tree[: tree.ntips]]
        output = tree.mod.edges_extend_tips_to_align()
        extensions = [
            node.dist - old for node, old in zip(output[: output.ntips], original)
        ]
        summary = (
            f"extend: extended {sum(v > 0 for v in extensions)}/{tree.ntips} tips; "
            f"root height={output.treenode.height:.6g}"
        )
    else:
        settings = {
            k: getattr(args, k) if getattr(args, k) is not None else v
            for k, v in DEFAULTS.items()
        }
        settings["nstarts"] = (
            args.nstarts
            if args.nstarts is not None
            else METHODS[args.method]["nstarts"]
        )
        settings.update(ncategories=args.ncat, lam=args.lam)
        result = tree.mod.edges_make_ultrametric(
            method=args.method, calibrations=calibrations, full=True, **settings
        )
        output = result["tree"]
        stable = result.get("solution_stable")
        stable = "unassessed" if stable is None else stable
        detail = (
            f"rate={result.get('rate')}"
            if args.method == "clock"
            else f"categories={args.ncat}"
            if args.method == "discrete"
            else f"lambda={args.lam}"
        )
        summary = (
            f"{args.method}: usable={result['fit_usable']}; "
            f"converged={result.get('converged')}; stable={stable}; "
            f"root age={output.treenode.height:.6g}; {detail}"
        )
        if args.report:
            record = dict(
                kind="toytree-ultrametric-report",
                schema_version=1,
                toytree_version=toytree.__version__,
                method=args.method,
                settings=settings,
                calibrations=calibrations or {tree.treenode.idx: (1.0, 1.0)},
                fit_usable=result["fit_usable"],
                failure_reasons=result["failure_reasons"],
                diagnostics={k: v for k, v in result.items() if k != "tree"},
            )
            report_text = (
                json.dumps(
                    _jsonify_value(record),
                    ensure_ascii=False,
                    allow_nan=False,
                    indent=2,
                )
                + "\n"
            )
        if not result["fit_usable"]:
            failure = ToytreeError(
                f"{args.method} fit is unusable "
                f"({', '.join(result['failure_reasons'])}): "
                f"{result.get('optimizer_message', 'no optimizer message')}. "
                "No output tree was written."
            )
    tree_text = None if failure else portable_newick(output)
    with ExitStack() as stack:
        commits = []
        if report_text is not None:
            commits.append(stack.enter_context(staged_file(report_text, args.report)))
        file_output = args.output is not None and str(args.output) != "-"
        if tree_text is not None and file_output:
            commits.append(stack.enter_context(staged_file(tree_text, args.output)))
        for commit in commits:
            commit()
        if args.stats:
            print(summary, file=sys.stderr)
        if failure:
            raise failure
        if not file_output:
            publish(tree_text, None)
