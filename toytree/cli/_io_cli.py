"""Lightweight export arguments and schema discovery for ``io``."""

from argparse import SUPPRESS, ArgumentParser
from pathlib import Path
from textwrap import dedent

from ._node_data_cli import SchemaAction
from .subparsers import SINGLE_TREE_INPUT_HELP, _formatter, _set_handler

EXPORT_DEFAULTS = {
    "exclude_features": False,
    "no_support": False,
    "no_lengths": False,
    "include_metadata": True,
    "nexus": False,
    "features_prefix": "&",
    "features_delim": ",",
    "features_assignment": "=",
    "features_pack": "|",
    "features_formatter": "auto",
    "write_single_feature": None,
}


class IOSchema(SchemaAction):
    """Describe export guarantees and restrictions without importing the writer."""

    data_format = {
        "kind": "toytree.tree-export",
        "defaults": {
            **EXPORT_DEFAULTS,
            "output_internal_labels": "support",
            "index": None,
        },
        "modes": {
            "metadata": {
                "flags": [],
                "description": (
                    "Preserve supported values, types, and scientific " "metadata."
                ),
            },
            "extended": {
                "flags": ["-m"],
                "description": (
                    "Extended NHX features without ToyTree type/metadata " "encoding."
                ),
            },
            "plain": {
                "flags": ["-x"],
                "description": (
                    "Plain Newick retaining selected internal labels and " "lengths."
                ),
            },
        },
        "format": {
            "nexus": "--nexus or a .nex/.nexus output suffix (case insensitive)",
            "newick": "Otherwise Newick, including stdout unless --nexus is supplied",
            "filenames": "Output paths are used exactly; suffixes are not rewritten",
        },
        "selection": (
            "One nonnegative zero-based --index; otherwise first "
            "tree with a collection warning"
        ),
        "labels": {
            "input": "-I parses internal labels",
            "output": "-L selects the written internal-label feature",
        },
        "omissions": {
            "-s": "Omit support",
            "-l": "Omit lengths; reject retained edge annotations",
            "-x": "Omit feature comments and ToyTree metadata",
        },
        "restrictions": [
            "--write-single-feature cannot be combined with NEXUS output",
            "Omitted features cannot be reintroduced by -L or --write-single-feature",
            "Delimiters and assignments must be nonempty and different",
            "Output packing must be nonempty and differ from delimiter and assignment",
            "Empty prefixes are supported; empty input unpack disables list unpacking",
        ],
        "publication": (
            "Serialize completely before atomic file replacement; "
            "omitted -o and -o - write stdout"
        ),
    }


def get_parser(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return parser for io command."""
    kwargs = dict(
        prog="io",
        usage="io [options]",
        help="convert Newick/NEXUS tree data with metadata",
        formatter_class=_formatter(120, 120),
        description=dedent(
            """
            -------------------------------------------------------------------
            | io: read, convert, and export tree data
            -------------------------------------------------------------------
            | Read a tree and write Newick or NEXUS, preserving supported data
            | and metadata by default. Use at the end of a pipeline to choose
            | the representation required by another program.
            | Use -m for extended NHX without ToyTree metadata encoding, or
            | -x for plain Newick, keeping support and branch lengths.
            | Select output internal labels with -L; -I controls input parsing.
            -------------------------------------------------------------------
            """
        ),
        epilog=dedent(
            """
            Examples
            --------
            # save a tree with its data and metadata (default)
            $ toytree io -i TRE.nwk -o SAVED.nwk

            # finish a pipeline with plain Newick, retaining support and lengths
            $ toytree root midpoint -i TRE.nwk | toytree io -x -o PLAIN.nwk

            # extended NHX features without ToyTree metadata encoding
            $ toytree io -i TRE.nwk -m -o EXTENDED.nhx

            # plain Newick with internal names instead of support
            $ toytree io -i TRE.nwk -x -L name -o NAMED.nwk

            # topology and tip names only
            $ toytree io -i TRE.nwk -x -s -l -o TOPOLOGY.nwk

            # select the second tree from a collection
            $ toytree io -i TREES.nwk --index 1 -o SELECTED.nwk

            # save as NEXUS using the output suffix
            $ toytree io -i TRE.nwk -o TRE.nex

            """
        ),
    )
    if parser:
        kwargs["name"] = kwargs.pop("prog")
        kwargs["add_help"] = False
        p = parser.add_parser(**kwargs)
    else:
        kwargs.pop("help", None)
        kwargs["add_help"] = False
        p = ArgumentParser(**kwargs)

    input_group = p.add_argument_group(title="Input")
    input_group.add_argument(
        "-i",
        "--input",
        type=str,
        metavar="path",
        help=SINGLE_TREE_INPUT_HELP,
    )
    input_group.add_argument(
        "-I",
        "--internal-labels",
        type=str,
        metavar="feature",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    input_group.add_argument(
        "--index",
        type=int,
        default=None,
        metavar="int",
        help=(
            "select one nonnegative, zero-based record [default: "
            "first tree with warning]"
        ),
    )

    output_group = p.add_argument_group(title="Output")
    output_group.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        help=(
            "optional output path; default writes to stdout; '-' "
            "also writes to stdout"
        ),
    )
    output_group.add_argument(
        "-x",
        "--exclude-features",
        action="store_true",
        help="plain Newick: omit feature comments; retain labels and branch lengths",
        default=SUPPRESS,
    )
    output_group.add_argument(
        "-m",
        "--no-metadata",
        dest="include_metadata",
        action="store_false",
        help="export extended NHX features without ToyTree metadata encoding",
        default=SUPPRESS,
    )
    output_group.add_argument(
        "--include-metadata",
        dest="include_metadata",
        action="store_true",
        default=SUPPRESS,
        help=SUPPRESS,
    )
    output_group.add_argument(
        "--no-include-metadata",
        dest="include_metadata",
        action="store_false",
        default=SUPPRESS,
        help=SUPPRESS,
    )
    output_group.add_argument(
        "--nexus",
        action="store_true",
        help=(
            "write NEXUS; inferred from .nex/.nexus paths; required "
            "for NEXUS on stdout"
        ),
        default=SUPPRESS,
    )
    output_group.add_argument(
        "-L",
        "--output-internal-labels",
        type=str,
        metavar="feature",
        default=SUPPRESS,
        help="feature to write as internal labels [support]; e.g. name",
    )
    output_group.add_argument(
        "-s",
        "--no-support",
        action="store_true",
        help="omit support values from labels, annotations, and metadata",
    )
    output_group.add_argument(
        "-l",
        "--no-lengths",
        action="store_true",
        help="omit branch lengths; combine with -x to discard edge annotations",
    )

    input_syntax = p.add_argument_group(title="Input Syntax (advanced)")
    input_syntax.add_argument(
        "-ifp",
        "--in-feature-prefix",
        type=str,
        metavar="str",
        default="&",
        help="input comment prefix [&]; may be empty",
    )
    input_syntax.add_argument(
        "-ifd",
        "--in-feature-delim",
        type=str,
        metavar="str",
        default=",",
        help="input metadata delimiter between key/value pairs [,]",
    )
    input_syntax.add_argument(
        "-ifa",
        "--in-feature-assignment",
        type=str,
        metavar="str",
        default="=",
        help="input metadata assignment token between key and value [=]",
    )
    input_syntax.add_argument(
        "-ifu",
        "--in-feature-unpack",
        type=str,
        metavar="str",
        default="|",
        help="input list unpack token [|]; empty disables unpacking",
    )

    output_formatting = p.add_argument_group(title="Output Formatting (advanced)")
    output_formatting.add_argument(
        "-fp",
        "--features-prefix",
        type=str,
        metavar="str",
        default=SUPPRESS,
        help="prefix for features in extended newick [&, use '&&NHX:' for NHX style]",
    )
    output_formatting.add_argument(
        "-fd",
        "--features-delim",
        type=str,
        metavar="str",
        default=SUPPRESS,
        help="nonempty delimiter between feature key/value pairs [,]",
    )
    output_formatting.add_argument(
        "-fa",
        "--features-assignment",
        type=str,
        metavar="str",
        default=SUPPRESS,
        help="nonempty assignment token between feature key and value [=]",
    )
    output_formatting.add_argument(
        "-fk",
        "--features-pack",
        type=str,
        metavar="str",
        default=SUPPRESS,
        help="nonempty token for packing list-like feature values [|]",
    )
    output_formatting.add_argument(
        "-ff",
        "--features-formatter",
        type=str,
        metavar="fmt",
        default=SUPPRESS,
        help="float formatter for feature values in output [auto: exact round trip]",
    )
    output_formatting.add_argument(
        "--write-single-feature",
        type=str,
        metavar="str",
        default=SUPPRESS,
        help="write one feature as name{value}; omit tags for missing/empty values",
    )

    discovery = p.add_argument_group(title="Discovery")
    discovery.add_argument(
        "--schema",
        action=IOSchema,
        nargs=0,
        help="show export modes, defaults, and argument schema without reading input",
    )

    options_group = p.add_argument_group(title="Options")
    options_group.add_argument(
        "-h",
        "--help",
        action="help",
        default=SUPPRESS,
        help="show this help message and exit",
    )

    _set_handler(p, "toytree.cli.cli_io:run_io")
    return p
