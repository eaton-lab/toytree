"""Lightweight parser and discovery for collapsing internal branches."""

import math
from argparse import ArgumentParser, ArgumentTypeError

from ._nested_cli import add_help_option, help_kwargs
from ._node_data_cli import SchemaAction
from ._tree_command_contracts import CONTRACTS
from .subparsers import SINGLE_TREE_INPUT_HELP


def finite_threshold(value):
    """Parse finite thresholds without importing the scientific runtime."""
    value = float(value)
    if not math.isfinite(value):
        raise ArgumentTypeError("threshold must be finite")
    return value


def distance_threshold(value):
    """Parse a finite nonnegative length threshold."""
    value = finite_threshold(value)
    if value < 0:
        raise ArgumentTypeError("distance threshold must be nonnegative")
    return value


class CollapseSchemaAction(SchemaAction):
    """Describe the portable tree output independently of scientific imports."""

    contract = CONTRACTS["collapse"]

    data_format = {"kind": "metadata-newick"}


def get_parser(parent=None):
    """Build grouped help, explicit selection options, and lazy execution."""
    summary = "collapse selected internal branches into polytomies"
    kwargs = help_kwargs(
        "collapse",
        summary,
        [
            "Select non-root internal nodes explicitly or by strict thresholds.",
            "Omitted thresholds are disabled; equality is retained.",
            "Criteria are combined by union; support uses its stored units and",
            "missing support does not match. Tips and the root cannot be selected.",
            "Preserve tip order, root-to-tip distances, and the root stem; pairwise",
            "tip distances can change. Removed nodes' data are discarded without",
            "aggregation; surviving nodes retain their values and metadata.",
            "Return metadata-preserving Newick; pipe to draw to inspect the result",
            "or io -x to export plain Newick for other tools.",
        ],
        [
            "toytree collapse -i TREE.nwk --min-support 70 "
            "| toytree draw --edge-labels support -o collapsed.svg",
            "toytree collapse -i TREE.nwk --min-dist 0.001 -o collapsed.nwk",
            "toytree collapse -i '((a,b)clade_A,c);' -I name -n name:clade_A --stats",
            "toytree collapse -i TREE.nwk -s 70 -d 0.001 | toytree io -x -o plain.nwk",
        ],
    )
    parser = (
        ArgumentParser(**kwargs)
        if parent is None
        else parent.add_parser("collapse", help=summary, **kwargs)
    )
    io = parser.add_argument_group("Input / Output")
    io.add_argument("-i", "--input", metavar="path", help=SINGLE_TREE_INPUT_HELP)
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
        help="parse internal labels as this feature (overrides auto-detect)",
    )
    selection = parser.add_argument_group(
        "Selection (at least one required; combined by union)"
    )
    selection.add_argument(
        "-n",
        "--nodes",
        nargs="+",
        metavar="str",
        help="internal nodes: name, index, idx:, name:, or ~regex; "
        "overlapping matches count once",
    )
    selection.add_argument(
        "-s",
        "--min-support",
        type=finite_threshold,
        metavar="float",
        help="collapse support < threshold in stored units; missing values are skipped",
    )
    selection.add_argument(
        "-d",
        "--min-dist",
        type=distance_threshold,
        metavar="float",
        help="collapse incoming length < threshold; finite and nonnegative",
    )
    reporting = parser.add_argument_group("Reporting")
    reporting.add_argument(
        "--stats", action="store_true", help="report collapsed-node count on stderr"
    )
    reporting.add_argument(
        "--schema",
        action=CollapseSchemaAction,
        nargs=0,
        help="print options, dependencies, and output contract; exit",
    )
    add_help_option(parser)
    parser.set_defaults(_handler="toytree.cli.cli_collapse:run_collapse")
    return parser
