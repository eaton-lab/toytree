"""Lightweight parser and discovery for renaming tree nodes."""

from argparse import ArgumentParser

from ._nested_cli import add_help_option, help_kwargs
from ._node_data_cli import SchemaAction
from ._tree_command_contracts import CONTRACTS
from .subparsers import SINGLE_TREE_INPUT_HELP, parse_bool


class RelabelSchemaAction(SchemaAction):
    """Describe portable tree output without scientific imports."""

    contract = CONTRACTS["relabel"]

    data_format = {"kind": "metadata-newick"}


def get_parser(parent=None):
    """Build grouped transformations, selection, and discovery options."""
    summary = "rename selected nodes using text rules or mappings"
    kwargs = help_kwargs(
        "relabel",
        summary,
        [
            "Transform tip names by default; --all-nodes includes internal names.",
            "Resolve queries and mappings against original names. Empty input names",
            "are skipped by bulk transforms; explicit mappings can name empty tips.",
            "Apply split/select/join, strip, stripleft, prepend, append, italic, then",
            "bold. Mapping replacements override these rules within the selection.",
            "Preserve topology, lengths, support, and other features. Bold/italic",
            "tags are stored in names, rather than applied only to a drawing.",
            "Return metadata-preserving Newick; pipe to draw to inspect labels or",
            "io -x to export plain Newick. A renaming operation is required.",
        ],
        [
            "toytree relabel -i tree.nwk -p species_ -o renamed.nwk",
            "toytree relabel -i tree.nwk -n '~^sample_' -a _replicate",
            "toytree relabel -i tree.nwk -m names.tsv --stats",
            "toytree relabel -i tree.nwk -d '|' --delim-idxs 0 2 --delim-join _",
            "toytree relabel -i tree.nwk --italic | toytree draw -o labels.svg",
            "toytree relabel -i tree.nwk -m names.tsv "
            "| toytree io -x -o renamed-plain.nwk",
        ],
    )
    parser = (
        ArgumentParser(**kwargs)
        if parent is None
        else parent.add_parser("relabel", help=summary, **kwargs)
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
    selection = parser.add_argument_group("Selection")
    selection.add_argument(
        "-n",
        "--nodes",
        nargs="+",
        metavar="str",
        help="name, index, idx:, name:, or ~regex; overlapping matches count once",
    )
    scope = selection.add_mutually_exclusive_group()
    scope.add_argument(
        "--tips-only",
        type=parse_bool,
        nargs="?",
        const=True,
        default=None,
        metavar="bool",
        help="restrict selected nodes to tips [true]; false includes internal nodes",
    )
    scope.add_argument(
        "--all-nodes",
        action="store_true",
        help="include internal nodes and the root in the selection",
    )
    mapping = parser.add_argument_group("Mapping")
    mapping.add_argument(
        "-m",
        "--imap",
        metavar="path",
        help="headerless TSV: selector and replacement; "
        "quoted fields allowed, extra columns ignored",
    )
    mapping.add_argument(
        "--allow-unmatched",
        action="store_true",
        help="warn and skip unmatched mapping names/regex; invalid indices still fail",
    )
    transforms = parser.add_argument_group("Text transformations")
    transforms.add_argument(
        "-d",
        "--delim",
        metavar="str",
        help="literal delimiter; split names before other transformations",
    )
    transforms.add_argument(
        "--delim-idxs",
        type=int,
        nargs="+",
        metavar="int",
        help="zero-based parts to retain; negative indices allowed; missing parts fail",
    )
    transforms.add_argument(
        "--delim-join",
        metavar="str",
        help="join selected parts [underscore]; requires --delim",
    )
    transforms.add_argument(
        "--strip",
        metavar="str",
        help="remove any of these characters from both ends (not an exact substring)",
    )
    transforms.add_argument(
        "--stripleft",
        metavar="str",
        help="remove any of these characters from the left end",
    )
    transforms.add_argument(
        "-p", "--prepend", metavar="str", help="prepend a constant string"
    )
    transforms.add_argument(
        "-a", "--append", metavar="str", help="append a constant string"
    )
    markup = parser.add_argument_group("Drawing markup")
    markup.add_argument(
        "--italic",
        action="store_true",
        help="store <i>...</i> in nonempty transformed names",
    )
    markup.add_argument(
        "--bold",
        action="store_true",
        help="store <b>...</b> in nonempty transformed names",
    )
    report = parser.add_argument_group("Reporting / Validation")
    report.add_argument(
        "--require-unique",
        action="store_true",
        help="require unique tip names across the complete resulting tree",
    )
    report.add_argument(
        "--stats",
        action="store_true",
        help="report selected and changed node counts on stderr",
    )
    report.add_argument(
        "--schema",
        action=RelabelSchemaAction,
        nargs=0,
        help="print options, dependencies, and output contract; exit",
    )
    add_help_option(parser)
    parser.set_defaults(_handler="toytree.cli.cli_relabel:run_relabel")
    return parser
