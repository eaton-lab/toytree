"""Lightweight distance options, capability registry, and discovery."""

import json
from argparse import ArgumentParser, ArgumentTypeError

from ._nested_cli import add_help_option, help_kwargs
from ._node_data_cli import SchemaAction
from ._tree_command_contracts import CONTRACTS


def _entry(description, method, normalize=False, lengths=False, restriction=None):
    return dict(
        description=description,
        method=method,
        normalization=normalize,
        branch_lengths=lengths,
        restriction=restriction,
    )


METRICS = {
    "rf": _entry("Robinson–Foulds split count", "get_treedist_rf", True),
    "rfi": _entry("Information-weighted RF", "get_treedist_rfi", True),
    "rfg_ms": _entry(
        "Matching split distance",
        "get_treedist_rfg_ms",
        restriction="Requires binary unrooted topology; no normalization.",
    ),
    "rfg_msi": _entry("Matching split information", "get_treedist_rfg_msi", True),
    "rfg_spi": _entry("Shared phylogenetic information", "get_treedist_rfg_spi", True),
    "rfg_mci": _entry("Mutual clustering information", "get_treedist_rfg_mci", True),
    "branch-score": _entry(
        "Kuhner–Felsenstein branch score",
        "get_treedist_kf_branch_score",
        lengths=True,
        restriction="Use comparable length units; includes terminal branches.",
    ),
    "quartet": _entry(
        "One quartet score",
        "get_treedist_quartet",
        restriction="Exact enumeration; undefined ratios are missing.",
    ),
    "quartet-all": _entry(
        "All quartet counts and scores",
        "get_treedist_quartets",
        restriction="Exact enumeration; counts are never complemented.",
    ),
}
QUARTET_SCORES = {
    "do_not_conflict": "Disagreement only when both quartets resolve differently.",
    "explicitly_agree": "Agreement requires the same resolved quartet.",
    "strict_joint_assertions": "Compare quartets resolved in both trees.",
    "semistrict_joint_assertions": (
        "Also include quartets unresolved in both trees in the denominator."
    ),
    "steel_and_penny": "Agreement includes quartets unresolved in both trees.",
    "symmetric_difference": "Resolved-quartet symmetric difference [default].",
    "symmetric_divergence": "Distance range 0–2; similarity range -1–1.",
    "similarity_to_reference": (
        "Unresolved comparisons contribute one third to similarity."
    ),
    "marczewski_steinhaus": "Resolved-quartet disagreement relative to their union.",
}
DEFAULT_MAX_QUARTETS = 1_000_000


class DistanceSchemaAction(SchemaAction):
    """Describe calculation capabilities without scientific imports."""

    contract = CONTRACTS["distance"]

    data_format = {
        "kind": "distance-result",
        "metrics": METRICS,
        "quartet_scores": QUARTET_SCORES,
        "undefined_json": None,
        "default_max_quartets": DEFAULT_MAX_QUARTETS,
    }


def positive_integer(value):
    """Require an explicit positive quartet budget."""
    try:
        result = int(value)
    except ValueError as exc:
        raise ArgumentTypeError("must be a positive integer") from exc
    if result <= 0:
        raise ArgumentTypeError("must be a positive integer")
    return result


def list_metrics(as_json=False):
    """Return the ordered metric catalog as text or JSON."""
    if as_json:
        return (
            json.dumps(
                {
                    "metrics": METRICS,
                    "quartet_scores": QUARTET_SCORES,
                    "default_max_quartets": DEFAULT_MAX_QUARTETS,
                },
                indent=2,
            )
            + "\n"
        )
    lines = ["Metric        Normalize  Lengths  Description"]
    for name, entry in METRICS.items():
        lines.append(
            f"{name:<13} {'yes' if entry['normalization'] else 'no':<10} "
            f"{'yes' if entry['branch_lengths'] else 'no':<8} {entry['description']}"
        )
        if entry["restriction"]:
            lines.append(f"  {entry['restriction']}")
    lines += ["", "Quartet scores (undefined ratios remain missing):"]
    lines += [
        f"  {name}: {description}" for name, description in QUARTET_SCORES.items()
    ]
    lines += [
        "",
        "Quartets require O(n choose 4) time and space; the CLI limit is "
        "1,000,000. Raise --max-quartets explicitly for larger comparisons.",
    ]
    return "\n".join(lines) + "\n"


def get_parser(parent=None):
    """Build a flat two-tree comparison command with grouped help."""
    summary = "compare two trees by topology or branch lengths"
    kwargs = help_kwargs(
        "distance",
        summary,
        [
            "Compare trees with identical, unique, nonempty tip names. RF,",
            "generalized RF, and quartet scores compare unrooted topology;",
            "branch-score also compares lengths, including terminal branches.",
            "Use comparable length units for branch-score. Roots and root stems",
            "do not affect comparisons; zero-length edges remain in the topology.",
            "Return a numeric value, a metric-value table for quartet-all, or",
            "structured JSON for downstream summaries. Undefined quartet ratios",
            "are nan in text and null in JSON. Exact quartets require O(n choose 4)",
            "time and space; use --list for score definitions and restrictions.",
        ],
        [
            "toytree distance -i first.nwk -j second.nwk -n",
            "cat first.nwk | toytree distance -j second.nwk --json",
            "toytree distance -i first.nwk -j second.nwk -m branch-score",
            "toytree distance -i first.nwk -j second.nwk "
            "-m quartet-all -o quartets.tsv",
            "toytree distance --list",
        ],
    )
    parser = (
        ArgumentParser(**kwargs)
        if parent is None
        else parent.add_parser("distance", help=summary, **kwargs)
    )
    group = parser.add_argument_group("Input / Output")
    group.add_argument(
        "-i",
        "--tree1",
        "--input",
        metavar="path",
        help="first tree: file/path/url/newick; '-' or piped stdin",
    )
    group.add_argument(
        "-j",
        "--tree2",
        metavar="path",
        help="second tree: file/path/url/newick; '-' for stdin; "
        "required for comparisons",
    )
    group.add_argument(
        "-o",
        "--output",
        metavar="path",
        help="output path (atomic replacement); default or '-' writes to stdout",
    )
    group = parser.add_argument_group("Metric selection")
    group.add_argument(
        "-m",
        "--metric",
        choices=METRICS,
        default="rf",
        metavar="name",
        help="comparison metric [rf]; use --list for names and restrictions",
    )
    group.add_argument(
        "-n",
        "--normalize",
        action="store_true",
        help="normalize RF/information distances; "
        "unsupported for rfg_ms, branch-score, quartets",
    )
    group.add_argument(
        "-q",
        "--quartet-metric",
        choices=QUARTET_SCORES,
        metavar="name",
        help="score for -m quartet [symmetric_difference]; see --list",
    )
    group.add_argument(
        "-s",
        "--similarity",
        action="store_true",
        help="return quartet similarities instead of distances; "
        "counts remain unchanged",
    )
    group.add_argument(
        "--max-quartets",
        type=positive_integer,
        metavar="int",
        help="maximum exact quartet count [1000000]; quartet modes only",
    )
    group = parser.add_argument_group("Formatting")
    group.add_argument(
        "-F",
        "--float-format",
        default="%.6g",
        metavar="fmt",
        help="single-number printf format for text [%%.6g]; JSON bypasses formatting",
    )
    group.add_argument(
        "--json",
        action="store_true",
        help="write structured JSON results or metric discovery",
    )
    group = parser.add_argument_group("Discovery")
    group.add_argument(
        "--list",
        action="store_true",
        help="list metrics, quartet scores, and restrictions; no trees needed",
    )
    group.add_argument(
        "--schema",
        action=DistanceSchemaAction,
        nargs=0,
        help="print options, dependencies, and output contract; exit",
    )
    add_help_option(parser)
    parser.set_defaults(_handler="toytree.cli.cli_distance:run_distance")
    return parser
