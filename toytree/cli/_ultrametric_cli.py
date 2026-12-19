"""Lightweight method discovery and options for ultrametric trees."""

import json
from argparse import SUPPRESS, Action, ArgumentParser

from ._nested_cli import add_help_option, help_kwargs
from ._node_data_cli import SchemaAction

METHODS = {
    "extend": dict(
        description="Extend terminal edges to align tips; no dating model.",
        nstarts=None,
        controls=[],
        units="input lengths",
        status="geometric transformation",
    ),
    "clock": dict(
        description="One shared rate; profiled fractional-Poisson pseudolikelihood.",
        nstarts=1,
        controls=["calibrations"],
        units="calibrated or relative time",
        status="validated",
    ),
    "discrete": dict(
        description="Finite mixture of rates; requires an explicit category count.",
        nstarts=8,
        controls=["calibrations", "ncat"],
        units="calibrated or relative time",
        status="validated ape::chronos compatibility",
    ),
    "relaxed": dict(
        description="Gamma-CDF relaxed rates; retained for compatibility.",
        nstarts=1,
        controls=["calibrations", "lam"],
        units="calibrated or relative time",
        status="compatibility only",
    ),
    "uncorrelated_lognormal": dict(
        description="Independent centered log rates with a supplied penalty.",
        nstarts=4,
        controls=["calibrations", "lam"],
        units="calibrated or relative time",
        status=(
            "validated at fixed lambda on positive branches; " "zero edges need caution"
        ),
    ),
    "correlated": dict(
        description="Rates correlated along lineages with a supplied penalty.",
        nstarts=4,
        controls=["calibrations", "lam"],
        units="calibrated or relative time",
        status="validated at fixed lambda",
    ),
}
DEFAULTS = dict(max_iter=100_000, max_fun=100_000, max_refine=20, ncores=1, seed=None)


class UltrametricSchema(SchemaAction):
    """Describe model capabilities without loading their implementations."""

    data_format = {
        "kind": "ultrametric-tree",
        "methods": METHODS,
        "optimization_defaults": DEFAULTS,
        "report": {"kind": "toytree-ultrametric-report", "schema_version": 1},
        "root": "Use the supplied root; exclude and preserve its stem.",
        "calibrations": "Exactly one internal node per selector; contemporaneous tips.",
    }


class RemovedFull(Action):
    """Give an actionable replacement for removed stderr reports."""

    def __call__(self, parser, namespace, values, option_string=None):
        parser.error("--full was removed; use --stats and/or --report path.")


def list_methods(as_json=False):
    """Return human-readable or JSON method discovery."""
    if as_json:
        return json.dumps(UltrametricSchema.data_format, indent=2) + "\n"
    lines = []
    for name, entry in METHODS.items():
        lines.extend(
            [
                f"{name}: {entry['description']}",
                f"  Units: {entry['units']}; status: {entry['status']}.",
            ]
        )
        if name != "extend":
            controls = ", ".join("--" + i for i in entry["controls"])
            lines.append(f"  Controls: {controls}; default starts: {entry['nstarts']}.")
    lines += [
        "",
        "Fitted models require at least two contemporaneous tips. Calibrations",
        "set time units; without calibrations root age is 1. No automatic model,",
        "category-count, or penalty selection is performed. Root stems are not fitted.",
        "All fitting methods accept iteration limits, starts, workers, and a seed;",
        "refinement rounds apply to fitting methods other than clock.",
    ]
    return "\n".join(lines) + "\n"


def get_parser(parent=None):
    """Build the flat command with grouped, consistently formatted help."""
    summary = "align tips or fit a time tree under a clock model"
    kwargs = help_kwargs(
        "make-ultrametric",
        summary,
        [
            "Extend terminal edges to align tips, or fit node ages under an explicit",
            "clock model. Extension is geometric; fitted models assume contemporaneous",
            "tips and retain the supplied root. Root the tree before fitting ages.",
            "Calibrations establish time units; without them fitted root age is 1.",
            "Return metadata-preserving Newick for draw or final export with io -x.",
            "Use --list to compare models, --stats for a concise summary, and --report",
            "to save fitting diagnostics. Unusable fits produce no output tree; a",
            "requested report is saved. Numerical usability is not model adequacy.",
        ],
        [
            "toytree make-ultrametric -i TREE.nwk -o aligned.nwk --stats",
            "toytree make-ultrametric -i TREE.nwk -m clock -c idx:-1=5 -o dated.nwk",
            "toytree make-ultrametric -i TREE.nwk -m discrete " "-k 3 -c idx:-1=5",
            "toytree make-ultrametric -i TREE.nwk -m uncorrelated_lognormal "
            "-l 0.5 --seed 123 -r fit.json -o dated.nwk",
            "toytree root midpoint -i TREE.nwk | toytree make-ultrametric -m clock "
            "| toytree draw -o dated.svg",
            "toytree make-ultrametric -i TREE.nwk -m clock "
            "| toytree io -x -o dated.nwk",
            "toytree make-ultrametric --list",
        ],
    )
    parser = (
        ArgumentParser(**kwargs)
        if parent is None
        else parent.add_parser("make-ultrametric", help=summary, **kwargs)
    )
    group = parser.add_argument_group("Input / Output")
    group.add_argument(
        "-i",
        "--input",
        metavar="path",
        help="tree input: file/path/url/newick; '-' or piped stdin",
    )
    group.add_argument(
        "-o",
        "--output",
        metavar="path",
        help="output tree path; default or '-' writes to stdout",
    )
    group.add_argument(
        "-I",
        "--internal-labels",
        metavar="str",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    group = parser.add_argument_group("Method and calibrations")
    group.add_argument(
        "-m",
        "--method",
        choices=METHODS,
        default="extend",
        metavar="method",
        help="transformation or fitting model [extend]; see --list",
    )
    group.add_argument(
        "-c",
        "--calibrations",
        nargs="+",
        action="extend",
        metavar="query",
        help="query=age or query=min-max; exactly one internal node per query",
    )
    group.add_argument(
        "-k",
        "--ncat",
        type=int,
        metavar="int",
        help="discrete only: required positive rate-category count",
    )
    group.add_argument(
        "-l",
        "--lam",
        type=float,
        metavar="float",
        help="relaxed/uncorrelated_lognormal/correlated: required positive penalty",
    )
    group = parser.add_argument_group("Optimization (fitted models only)")
    for flag, description in [
        ("max-iter", "maximum optimizer iterations [100000]"),
        ("max-fun", "maximum function evaluations [100000]"),
        ("max-refine", "alternating refinement rounds [20]; unavailable for clock"),
        (
            "nstarts",
            "starts [discrete: 8; UCLN/correlated: 4; others: 1]; see --list",
        ),
        ("ncores", "worker processes for multistart [1]"),
        ("seed", "non-negative random seed for reproducible multistart"),
    ]:
        flags = ["-j", "--ncores"] if flag == "ncores" else ["--" + flag]
        group.add_argument(*flags, type=int, metavar="int", help=description)
    group = parser.add_argument_group("Reports")
    group.add_argument(
        "--stats", action="store_true", help="print extension or fit summary to stderr"
    )
    group.add_argument(
        "-r",
        "--report",
        metavar="path",
        help="save JSON diagnostics, including unusable fits; fitting only",
    )
    group.add_argument("--full", action=RemovedFull, nargs=0, help=SUPPRESS)
    group = parser.add_argument_group("Discovery")
    group.add_argument(
        "--list",
        action="store_true",
        help="list methods, controls, units, and validation qualifications",
    )
    group.add_argument(
        "--json",
        action="store_true",
        help="JSON discovery with --list; use --report path for fitting results",
    )
    group.add_argument(
        "--schema",
        action=UltrametricSchema,
        nargs=0,
        help="show command schema without reading a tree",
    )
    add_help_option(parser)
    parser.set_defaults(
        _handler="toytree.cli.cli_make_ultrametric:run_make_ultrametric"
    )
    return parser
