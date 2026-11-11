"""Lightweight consensus command help and discovery."""

from argparse import ArgumentParser, ArgumentTypeError
from math import isfinite

from ._nested_cli import add_help_option, help_kwargs
from ._node_data_cli import SchemaAction
from ._tree_command_contracts import CONTRACTS


class ConsensusSchemaAction(SchemaAction):
    """Describe portable tree output without importing inference."""

    contract = CONTRACTS["consensus"]

    data_format = {"kind": "metadata-newick"}


def frequency(value):
    """Validate the inclusive split-frequency cutoff before reading input."""
    try:
        result = float(value)
    except ValueError as exc:
        raise ArgumentTypeError("frequency must be a finite number in [0, 1]") from exc
    if not isfinite(result) or not 0 <= result <= 1:
        raise ArgumentTypeError("frequency must be a finite number in [0, 1]")
    return result


def get_parser(parent=None):
    """Build inference, target mapping, and reporting options."""
    summary = "infer consensus splits or map support onto a target tree"
    kwargs = help_kwargs(
        "consensus",
        summary,
        [
            "Read all trees from Newick or NEXUS with identical, unique tip names.",
            "Infer compatible unrooted splits using an inclusive split frequency",
            "cutoff; support is a fraction from 0 to 1. Tied conflicting splits",
            "collapse. Lengths average trees containing each split, combining",
            "equivalent basal/unary edges and excluding root stems.",
            "Use --target to map support and optional numeric summaries onto an",
            "existing topology. Normal mapping unroots the target; --ultrametric",
            "retains its root and adds height summaries from rooted ultrametric",
            "sources. Mapping annotates, rather than replaces, target lengths.",
            "Return metadata-preserving Newick; pipe to draw for support labels",
            "or get-data to inspect summaries and their metadata.",
        ],
        [
            "toytree consensus -i trees.nwk -m 0.5 | toytree draw "
            "--edge-labels support --edge-labels-format '{:.2f}' -o consensus.svg",
            "toytree consensus -i trees.nwk -m 1 | toytree io -x -o strict.nwk",
            "cat trees.nwk | toytree consensus --stats -o consensus.nwk",
            "toytree consensus -i trees.nwk -t reference.nwk -o supported.nwk",
            "toytree consensus -i rates.nwk -F rate -o rates-summary.nwk",
            "toytree consensus -i posterior.nwk -t rooted.nwk -u -o summarized.nwk",
        ],
    )
    parser = (
        ArgumentParser(**kwargs)
        if parent is None
        else parent.add_parser("consensus", help=summary, **kwargs)
    )
    io = parser.add_argument_group("Input / Output")
    io.add_argument(
        "-i",
        "--input",
        metavar="path",
        help="multi-tree input: file/path/url/newick; '-' or piped stdin",
    )
    io.add_argument(
        "-o",
        "--output",
        metavar="path",
        help="output path (atomic replacement); default or '-' writes to stdout",
    )
    io.add_argument(
        "-I",
        "--internal-labels",
        metavar="str",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    selection = parser.add_argument_group("Topology")
    selection.add_argument(
        "-m",
        "--min-freq",
        type=frequency,
        metavar="float",
        help="inclusive cutoff [0.0]: 0 includes compatible minority splits; "
        "1 is strict",
    )
    selection.add_argument(
        "-t",
        "--target",
        metavar="path",
        help="map onto this tree instead of inferring topology; incompatible with -m",
    )
    mapping = parser.add_argument_group("Feature mapping")
    mapping.add_argument(
        "-f",
        "--features",
        nargs="+",
        metavar="str",
        help="numeric node features; declared edge-owned features "
        "are routed automatically",
    )
    mapping.add_argument(
        "-F",
        "--edge-features",
        nargs="+",
        metavar="str",
        help="numeric edge features; inference already includes dist summaries",
    )
    mapping.add_argument(
        "-u",
        "--ultrametric",
        action="store_true",
        help="rooted target and rooted ultrametric sources; "
        "include height summaries; requires -t",
    )
    mapping.add_argument(
        "-c",
        "--conditional",
        action="store_true",
        help="restrict terminal edge samples to matching local attachment; "
        "unrooted mapping only",
    )
    report = parser.add_argument_group("Reporting / Discovery")
    report.add_argument(
        "--stats",
        action="store_true",
        help="report source-tree, tip, and internal branch counts on stderr",
    )
    report.add_argument(
        "--schema",
        action=ConsensusSchemaAction,
        nargs=0,
        help="print options, dependencies, and output contract; exit",
    )
    add_help_option(parser)
    parser.set_defaults(_handler="toytree.cli.cli_consensus:run_consensus")
    return parser
