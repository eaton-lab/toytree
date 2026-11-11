"""Lightweight selection modes and discovery for pruning trees."""

from argparse import ArgumentParser

from ._nested_cli import add_help_option, help_kwargs
from ._node_data_cli import SchemaAction
from ._tree_command_contracts import CONTRACTS
from .subparsers import SINGLE_TREE_INPUT_HELP


class PruneSchemaAction(SchemaAction):
    """Describe portable tree output without loading the scientific runtime."""

    contract = CONTRACTS["prune"]

    data_format = {"kind": "metadata-newick"}


def get_parser(parent=None):
    """Build three exclusive selection modes with shared root and path controls."""
    summary = "keep selected nodes, drop tips, or extract a complete clade"
    kwargs = help_kwargs(
        "prune",
        summary,
        [
            "Keep the minimal structure connecting --nodes, remove tips with",
            "--drop, or retain every descendant of the --clade common ancestor.",
            "Queries accept names, indices, idx:, name:, and ~regular expressions.",
            "Keeping an internal node does not implicitly keep its descendants.",
            "Keep/drop use the retained nodes' common ancestor as the root unless",
            "--require-root retains the original root and its connecting paths.",
            "Preserve relative tip order and distances among retained nodes;",
            "--not-preserve-dists discards suppressed lengths in keep/drop mode.",
            "Removed-node data are discarded; surviving values are not aggregated.",
            "Return metadata-preserving Newick; pipe to draw to inspect the result",
            "or io -x to export plain Newick for other tools.",
        ],
        [
            "toytree prune -i TREE.nwk -n a c d -o pruned.nwk",
            "toytree prune -i TREE.nwk --drop '~outgroup' --stats",
            "toytree prune -i TREE.nwk --clade a c | toytree draw -o clade.svg",
            "toytree prune -i TREE.nwk -n a b --require-root --include-stem",
            "toytree prune -i TREE.nwk -n idx:0 name:001 | toytree io -x -o plain.nwk",
        ],
    )
    parser = (
        ArgumentParser(**kwargs)
        if parent is None
        else parent.add_parser("prune", help=summary, **kwargs)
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
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    group = parser.add_argument_group("Selection (exactly one required)")
    modes = group.add_mutually_exclusive_group(required=True)
    modes.add_argument(
        "-n",
        "--nodes",
        nargs="+",
        metavar="str",
        help="keep individual nodes and their connecting structure; "
        "may include internal nodes",
    )
    modes.add_argument(
        "-d",
        "--drop",
        nargs="+",
        metavar="str",
        help="drop selected tips; reject internal nodes, the root, "
        "and removal of every tip",
    )
    modes.add_argument(
        "-c",
        "--clade",
        nargs="+",
        metavar="str",
        help="keep the entire clade at the selections' common ancestor, "
        "including unselected descendants",
    )
    lengths = parser.add_argument_group("Root / Lengths")
    lengths.add_argument(
        "-r",
        "--require-root",
        action="store_true",
        help="keep/drop: retain the original root and connecting paths, even if unary",
    )
    lengths.add_argument(
        "-p",
        "--not-preserve-dists",
        action="store_true",
        help="keep/drop: discard suppressed lengths instead of "
        "adding them to retained paths",
    )
    lengths.add_argument(
        "--include-stem",
        action="store_true",
        help="retain the returned root's original incoming length; default is zero",
    )
    report = parser.add_argument_group("Reporting")
    report.add_argument(
        "--stats",
        action="store_true",
        help="report before/after tip and node counts on stderr",
    )
    report.add_argument(
        "--schema",
        action=PruneSchemaAction,
        nargs=0,
        help="print options, dependencies, and output contract; exit",
    )
    add_help_option(parser)
    parser.set_defaults(_handler="toytree.cli.cli_prune:run_prune")
    return parser
