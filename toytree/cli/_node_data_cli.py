"""Lightweight option definitions and discovery for node data commands."""

import argparse
import json

from ._help_links import workflow_help

VALUE_DTYPES = ("auto", "str", "int", "float", "bool", "json")


class ExplicitStore(argparse.Action):
    """Retain explicit default-valued options for mode applicability checks."""

    def __call__(self, parser, namespace, values, option_string=None):
        supplied = set(getattr(namespace, "_explicit_options", ()))
        supplied.add(self.dest)
        namespace._explicit_options = tuple(sorted(supplied))
        setattr(namespace, self.dest, values)


class SchemaAction(argparse.Action):
    """Describe parser options without importing data or plotting runtimes."""

    data_format = {"kind": "toytree.node-data", "schema_version": 1}
    contract = None

    def __call__(self, parser, namespace, values, option_string=None):
        options = []
        for group in parser._action_groups:
            for action in group._group_actions:
                if not action.option_strings or action.help == argparse.SUPPRESS:
                    continue
                options.append(
                    {
                        "flags": action.option_strings,
                        "destination": action.dest,
                        "group": group.title,
                        "metavar": action.metavar,
                        "nargs": action.nargs,
                        "choices": list(action.choices) if action.choices else None,
                        "default": action.default
                        if action.default != argparse.SUPPRESS
                        else None,
                        "help": action.help,
                    }
                )
        print(
            json.dumps(
                {
                    "kind": "toytree.cli-schema",
                    "schema_version": 1,
                    "command": parser.prog,
                    "options": options,
                    "data_format": self.data_format,
                    **(
                        {"contract": parser._node_data_contract}
                        if hasattr(parser, "_node_data_contract")
                        else {"contract": self.contract}
                        if self.contract is not None
                        else {}
                    ),
                },
                indent=2,
            )
        )
        parser.exit()


def get_data_parser(parent=None, *, command="set-data"):
    """Build current commands and compatibility routes from one definition."""
    from pathlib import Path

    from .subparsers import (
        SINGLE_TREE_INPUT_HELP,
        _formatter,
        _parse_int_or_str,
    )

    legacy = command in {"set-node-data", "get-node-data"}
    getter = command.startswith("get-")
    loader = command == "load-data"
    setter = not getter and not loader
    descriptions = {
        "set-data": "assign values and edit metadata for one feature",
        "load-data": "load tree features from a table or generated JSON",
        "get-data": "inspect node values and feature metadata",
        "set-node-data": "assign feature values to nodes and return tree",
        "get-node-data": "return tabular feature data from tree nodes",
    }
    examples = {
        "set": (
            "$ toytree set-data -i TREE.nwk -f habitat "
            "--set a=forest b=grassland --dtype str --type categorical\n"
            "$ toytree set-data -i TREE.nwk -f rate --set a=0.1 --association edge\n"
            "$ toytree set-data -i TREE.nwk -f habitat --note source=survey\n"
            "$ toytree load-data -i TREE.nwk --table traits.tsv "
            "--column-dtype habitat_probs=json "
            "| toytree set-data -f habitat --type categorical"
        ),
        "load": (
            "# traits.tsv (tab-separated; probability cells contain JSON arrays):\n"
            "# name  mass  sample_id  habitat    habitat_probs\n"
            "# a     1.5   001        forest     [0.9, 0.1]\n"
            "# b     2.0   002        grassland  [0.2, 0.8]\n"
            "# Parse values, then declare interpretation and probability order:\n"
            "$ toytree load-data -i TREE.nwk --table traits.tsv \\\n"
            "    --column-dtype mass=float --column-dtype sample_id=str \\\n"
            "    --column-dtype habitat=str --column-dtype habitat_probs=json \\\n"
            "  | toytree set-data -f habitat --type categorical \\\n"
            "      --state-labels forest grassland \\\n"
            "  | toytree set-data -f habitat_probs --type probabilities \\\n"
            "      --state-labels forest grassland > annotated.nwk\n"
            "$ toytree get-data -i annotated.nwk --metadata\n"
            "$ toytree get-data -i annotated.nwk -f habitat_probs --long\n"
            "$ toytree load-data -i TREE.nwk --table traits.csv --separator ','\n"
            "$ toytree load-data -i TREE.nwk --from-json data.json --validate-only\n"
            "$ cat traits.tsv | toytree load-data -i TREE.nwk --table - "
            "--column-dtype habitat_probs=json"
        ),
        "get": (
            "$ toytree get-data -i TREE.nwk --metadata\n"
            "$ toytree get-data -i TREE.nwk -f habitat -H\n"
            "$ toytree get-data -i TREE.nwk -n idx:0 name:a -f name dist\n"
            "$ toytree get-data -i annotated.nwk -f habitat_probs --long\n"
            "$ toytree get-data -i TREE.nwk -f dist -F %.3g -o distances.tsv\n"
            "$ toytree get-data -i TREE.nwk --json -o data.json\n"
            "$ toytree load-data -i TREE.nwk --from-json data.json"
        ),
    }
    detail = (
        "Select nodes and features to inspect their values as a table.\n"
        "Use --metadata for feature ownership, state order, notes, and coverage,\n"
        "or --long to inspect probability components in declared state order.\n"
        "Export lossless JSON with --json for reloading with load-data --from-json."
        if getter
        else "Match table rows to nodes, or restore indexed records and metadata\n"
        "from get-data JSON. Table imports update matching values by default;\n"
        "--replace replaces entire imported columns.\n"
        "Return metadata-preserving Newick; pipe to set-data to declare feature\n"
        "interpretation, or get-data --metadata to inspect the result."
        if loader
        else "Assign values to selected nodes or edit one feature's interpretation\n"
        "and notes while retaining unspecified values and metadata.\n"
        "Categorical states are inferred when no state declaration exists;\n"
        "probability vectors require declared states in component order.\n"
        "Return metadata-preserving Newick for inference or drawing; pipe to\n"
        "get-data --metadata to inspect feature interpretation and coverage."
    )
    kwargs = dict(
        usage=f"{command} [options]",
        add_help=False,
        formatter_class=_formatter(120, 44),
        description=(
            f"-------------------------------------------------------------------\n"
            f"| {command}: {descriptions[command]}\n"
            f"-------------------------------------------------------------------\n"
            + "\n".join("| " + line for line in detail.splitlines())
            + "\n"
            "-------------------------------------------------------------------"
        ),
        epilog="Examples\n--------\n"
        + examples["get" if getter else "load" if loader else "set"],
    )
    if parent is None:
        parser = argparse.ArgumentParser(prog=command, **kwargs)
    else:
        parser = parent.add_parser(command, help=descriptions[command], **kwargs)
        if legacy:
            parent._choices_actions[:] = [
                a for a in parent._choices_actions if a.dest != command
            ]

    io = parser.add_argument_group("Input / Output")
    io.add_argument("-i", "--input", metavar="path", help=SINGLE_TREE_INPUT_HELP)
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        help="optional output path; default writes to stdout"
        if legacy
        else "output path; default or '-' writes to stdout",
    )
    io.add_argument(
        "-I",
        "--internal-labels",
        metavar="str",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    if getter:
        group = parser.add_argument_group("Selection")
        group.add_argument(
            "-n",
            "--nodes",
            nargs="+",
            metavar="str",
            help="node queries: idx, name, idx:0, name:001, or ~regex",
        )
        group.add_argument(
            "-f",
            "--features",
            nargs="+",
            metavar="str",
            help="one or more feature columns; omitted selects all",
        )
        group.add_argument(
            "-t",
            "--tips-only",
            action="store_true",
            help="intersect with tips; a valid empty intersection returns zero rows",
        )
        group = parser.add_argument_group("Formatting")
        group.add_argument(
            "-s",
            "--separator",
            default="\t",
            metavar="str",
            help="delimited output separator [\\t]",
        )
        group.add_argument(
            "-H",
            "--human-readable",
            action="store_true",
            help="aligned table; overrides --separator",
        )
        group.add_argument(
            "-m", "--missing", metavar="str", help="display value for missing data"
        )
        group.add_argument(
            "-F",
            "--float-format",
            metavar="fmt",
            help="single floating conversion, e.g. %%.6f or %%.6g; ignored by --json",
        )
        group.add_argument(
            "-N",
            "--index-by-name",
            action="store_true",
            help="display names (duplicates allowed); idx fallback for empty names",
        )
        group.add_argument(
            "--json",
            action="store_true",
            help="lossless JSON; ignores presentation options",
        )
        group = parser.add_argument_group("Inspection")
        group.add_argument(
            "--metadata",
            action="store_true",
            help="feature interpretation and coverage; text is human-readable",
        )
        group.add_argument(
            "--long",
            action="store_true",
            help="probability rows in declared state order",
        )
    else:
        # All handlers share an internal namespace; only relevant options are
        # accepted by each public command. Representation uses dtype throughout.
        parser.set_defaults(
            feature=None,
            assignments=None,
            default=None,
            inherit=False,
            edge=False,
            association=None,
            state_labels=None,
            state_label_dtype=None,
            type=None,
            note=None,
            remove_note=None,
            clear_metadata=False,
            dtype="auto",
            table=None,
            from_json=None,
            table_sep="\t",
            table_query_column=None,
            table_headers=None,
            column_dtypes=None,
            table_missing=None,
            replace=False,
            table_query_regex=False,
            table_allow_unmatched=False,
        )
        if setter:
            group = parser.add_argument_group("Mode" if legacy else "Assignments")
            group.add_argument(
                "-f", "--feature", metavar="name", help="feature to edit"
            )
            group.add_argument(
                "-s",
                "--set",
                dest="assignments",
                nargs="+",
                metavar="query=val",
                help="one or more query=value assignments; "
                "omit for metadata-only edits",
            )
            group.add_argument(
                "-d",
                "--default",
                metavar="value",
                help="fallback value for unlisted nodes",
            )
            group.add_argument(
                "--inherit",
                action="store_true",
                help="inherit --set assignments to descendants; requires --set",
            )
            group.add_argument(
                "--dtype",
                dest="dtype",
                action=ExplicitStore,
                choices=VALUE_DTYPES,
                default="auto",
                metavar="dtype",
                help="parse as auto, str, int, float, bool, or json",
            )
            group = parser.add_argument_group("Metadata (one --feature)")
            group.add_argument(
                "--association",
                choices=("node", "edge"),
                metavar="str",
                help="feature ownership: node or edge",
            )
            group.add_argument("--edge", action="store_true", help=argparse.SUPPRESS)
            group.add_argument(
                "--state-labels",
                nargs="+",
                metavar="str",
                help="ordered categorical states or probability components",
            )
            group.add_argument(
                "--state-label-dtype",
                choices=("str", "int"),
                metavar="dtype",
                help="label representation: str or int; "
                "retain existing dtype, otherwise str",
            )
            group.add_argument(
                "--type",
                dest="type",
                choices=("categorical", "probabilities"),
                metavar="str",
                help="scientific interpretation: categorical or probabilities",
            )
            group.add_argument(
                "--note",
                action="append",
                metavar="key=value",
                help="patch a note; repeat for multiple keys",
            )
            group.add_argument(
                "--remove-note",
                action="append",
                metavar="key",
                help="remove an existing note; excludes --clear-metadata",
            )
            group.add_argument(
                "--clear-metadata",
                action="store_true",
                help="clear interpretation and notes, retaining ownership",
            )
        if loader or legacy:
            group = parser.add_argument_group("From Table" if legacy else "Data Source")
            sources = group.add_mutually_exclusive_group(required=loader)
            sources.add_argument(
                "-t",
                "--table",
                type=Path,
                metavar="path",
                help="table path; '-' reads stdin",
            )
            sources.add_argument(
                "--from-json",
                metavar="path",
                help="generated node-data JSON; '-' reads stdin",
            )
            if not legacy:
                group = parser.add_argument_group("Table Options")

            def table_option(old, new, **kwargs):
                flags = old if legacy else new
                return group.add_argument(*flags, **kwargs)

            table_option(
                ["-ts", "--table-sep"],
                ["--separator"],
                dest="table_sep",
                action=ExplicitStore,
                default="\t",
                metavar="str",
                help="literal separator [\\t], or whitespace",
            )
            table_option(
                ["-tc", "--table-query-column"],
                ["--query-column"],
                dest="table_query_column",
                type=_parse_int_or_str,
                metavar="idx|name",
                help="query column position/name, or index for row indices",
            )
            table_option(
                ["-th", "--table-headers"],
                ["--headers"],
                dest="table_headers",
                nargs="+",
                metavar="str",
                help="feature names for headerless tables, excluding query column",
            )
            group.add_argument(
                "--column-dtype",
                dest="column_dtypes",
                action="append",
                metavar="feature=dtype",
                help="column parsing: auto, str, int, float, bool, or json; "
                "repeat as needed",
            )
            table_option(
                ["--table-missing"],
                ["--missing"],
                dest="table_missing",
                action="append",
                metavar="str",
                help="missing tokens replace the default empty cell",
            )
            table_option(
                ["-tu", "--table-allow-unmatched"],
                ["--allow-unmatched"],
                dest="table_allow_unmatched",
                action="store_true",
                help="skip unmatched queries and report each once",
            )
            group.add_argument(
                "--replace", action="store_true", help="fill unlisted nodes with NaN"
            )
            if legacy:
                group.add_argument(
                    "-tr",
                    "--table-query-regex",
                    action="store_true",
                    help=argparse.SUPPRESS,
                )
    if legacy and setter:
        parser.epilog += (
            "\n\n# From Table\n"
            "$ toytree set-node-data -i TREE.nwk --table traits.tsv "
            "--column-dtype habitat_probs=json\n"
            "$ toytree set-node-data -i TREE.nwk --from-json data.json"
        )
    from ._node_data_contract import data_contract

    parser._node_data_contract = data_contract(command)
    parser.epilog += workflow_help(command)
    group = parser.add_argument_group("Options")
    if not getter:
        group.add_argument(
            "--validate-only",
            action="store_true",
            help="validate edits and portable serialization without writing",
        )
    group.add_argument(
        "--schema",
        action=SchemaAction,
        nargs=0,
        help="print argument discovery JSON without reading input",
    )
    group.add_argument(
        "-h", "--help", action="help", help="show this help message and exit"
    )
    parser.set_defaults(
        _handler=(
            "toytree.cli.cli_get_node_data:run_get_node_data"
            if getter
            else "toytree.cli.cli_set_node_data:run_set_node_data"
        )
    )
    return parser
