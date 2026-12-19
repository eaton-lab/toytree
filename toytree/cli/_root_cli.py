"""Lightweight nested rooting command definitions; no scientific imports."""

import json
from argparse import SUPPRESS, ArgumentParser
from pathlib import Path

from ._nested_cli import MethodAction, add_help_option, help_kwargs
from ._node_data_cli import SchemaAction
from .subparsers import (
    SINGLE_TREE_INPUT_HELP,
)

METHODS = {
    "outgroup": "root above a selected node or the MRCA of an outgroup",
    "midpoint": "root halfway along the longest tip-to-tip path",
    "mad": "minimize ancestor deviation using branch lengths",
    "dlc": "minimize reconciliation cost against a rooted species tree",
    "unroot": "collapse the root split while retaining unrooted relationships",
}
MAD_PIPELINE = (
    "toytree root mad -i TREE.nwk --stats --store-scores \\\n"
    "    | toytree draw --edge-colors MAD --edge-colormap Blues -o rooted.svg"
)
DETAILS = {
    "outgroup": [
        "Select a valid outgroup by name, index, idx:, name:, or ~regex.",
        "Queries must define a valid outgroup split.",
        "New roots bisect the selected edge unless --root-dist is supplied.",
        "An existing root on the selected split retains its position by default.",
        "Return a rooted metadata-preserving Newick tree for analysis or drawing.",
    ],
    "midpoint": [
        "Use branch lengths to place the root midway between the most distant tips.",
        "This assumes clock-like rates and contemporaneous tips.",
        "Return a rooted metadata-preserving Newick tree; pipe to view or draw",
        "to inspect the inferred root, or io -x to export plain Newick.",
    ],
    "mad": [
        "Optimize root placement using additive lengths and contemporaneous tips.",
        "Requires a binary underlying topology; --nodes restricts root placement.",
        "--stats reports the summary; --store-scores saves per-edge MAD features.",
        "MAD_root_prob contains descriptive weights, not posterior probabilities.",
        "Score names are protected; use a prefix or explicit overwrite.",
        "Return metadata-preserving Newick; pipe to draw to color edges by saved",
        "MAD scores, or get-data to inspect them before further analysis.",
    ],
    "dlc": [
        "Search root edges by weighted duplication/loss/coalescence cost.",
        "Use exact tip-name matching, an imap table, or regex-delimited labels.",
        "Reconciliation uses deterministic lowest-common-ancestor assignments.",
        "DLC_root_prob weights tied best edges; it is not a posterior probability.",
        "Score names are protected; use a prefix or explicit overwrite.",
        "Return the rooted gene tree as metadata-preserving Newick; --store-scores",
        "retains per-edge scores for inspection with get-data or plotting with draw.",
    ],
    "unroot": [
        "Collapse the binary root and combine its two incident edge lengths.",
        "Preserve tip-to-tip distances and track registered features with their edges.",
        "The removed root node and its arbitrary node metadata are not retained.",
        "Return unrooted metadata-preserving Newick; pipe to another root method",
        "to choose a new root, or io -x for exchange with other tree tools.",
    ],
}
EXAMPLES = {
    "outgroup": [
        "toytree root outgroup -i TREE.nwk -n name:A name:B -o ROOTED.nwk",
        "toytree root outgroup -i TREE.nwk -n '~prefix' --root-dist 0.1",
        "toytree root outgroup -i TREE.nwk -n A | toytree io -x -o PLAIN.nwk",
    ],
    "midpoint": [
        "toytree root midpoint -i TREE.nwk -o ROOTED.nwk",
        "toytree rtree unittree -n 10 --seed 123 | toytree root midpoint | "
        "toytree view",
    ],
    "mad": [
        MAD_PIPELINE,
        "toytree root mad -i TREE.nwk --store-scores -p comparison -o SCORED.nwk",
        "toytree root mad -i TREE.nwk -n A B --min-dist 1e-10 -o ROOTED.nwk",
    ],
    "dlc": [
        "toytree root dlc -i GENE.nwk --species-tree SPECIES.nwk --imap IMAP.tsv",
        "toytree root dlc -i GENE.nwk --species-tree SPECIES.nwk \\\n"
        "    --delim '\\|' --delim-idxs 0 --stats --store-scores -o ROOTED.nwk",
        "toytree root dlc -i GENE.nwk --species-tree SPECIES.nwk \\\n"
        "    --weight-duplications 3 --weight-losses 1 --weight-coalescences 0",
    ],
    "unroot": [
        "toytree root unroot -i TREE.nwk -o UNROOTED.nwk",
        "toytree root unroot -i TREE.nwk | toytree root outgroup -n A",
    ],
}


def show_help(args):
    """Print the method overview without importing rooting implementations."""
    if args.json and not args.list:
        raise ValueError("--json requires --list")
    if args.list:
        records = [method_record(name) for name in METHODS]
        if args.json:
            print(
                json.dumps(
                    {
                        "kind": "toytree.root-methods",
                        "schema_version": 1,
                        "methods": records,
                    },
                    indent=2,
                )
            )
        else:
            for record in records:
                print(f"{record['method']}: {record['description']}")
                print("  " + "; ".join(record["restrictions"]))
        return
    args._root_parser.print_help()


def get_parser_root(parent=None):
    """Build a standalone or registered nested rooting parser."""
    kwargs = help_kwargs(
        "root",
        "root or unroot trees using a selected method",
        [
            "Place a root using an outgroup, branch lengths (midpoint or MAD),",
            "or gene/species reconciliation (DLC); unroot removes the root split.",
            "Return metadata-preserving Newick with retained node and edge features.",
            "Pipe to view or draw to inspect the result, or io -x for plain Newick.",
        ],
        [
            "toytree root outgroup -i TREE.nwk -n A B -o ROOTED.nwk",
            "toytree root midpoint --help",
            MAD_PIPELINE,
        ],
    )
    kwargs["usage"] = "root method [options]"
    p = (
        parent.add_parser(
            "root", help="root or unroot trees using a selected method", **kwargs
        )
        if parent is not None
        else ArgumentParser(**kwargs)
    )
    p.set_defaults(_handler="toytree.cli._root_cli:show_help", _root_parser=p)
    methods = p.add_subparsers(
        dest="method", title="Methods", metavar="method", action=MethodAction
    )
    for name, summary in METHODS.items():
        _add_method(methods, name, summary)
    discovery = p.add_argument_group("Discovery")
    discovery.add_argument(
        "--list", action="store_true", help="list rooting methods and restrictions"
    )
    discovery.add_argument(
        "--json", action="store_true", help="structured discovery; requires --list"
    )
    add_help_option(p)
    return p


def _add_method(methods, name, summary):
    p = methods.add_parser(
        name,
        help=summary,
        **help_kwargs(f"root {name}", summary, DETAILS[name], EXAMPLES[name]),
    )
    p.set_defaults(_handler="toytree.cli.cli_root:run_root")
    io = p.add_argument_group("Input / Output")
    io.add_argument("-i", "--input", metavar="path", help=SINGLE_TREE_INPUT_HELP)
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        help="optional output path; default writes to stdout; '-' also writes "
        "to stdout",
    )
    io.add_argument(
        "-I",
        "--internal-labels",
        metavar="str",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    if name in {"outgroup", "mad"}:
        selection = p.add_argument_group("Selection")
        selection.add_argument(
            "-n",
            "--nodes",
            nargs="+",
            metavar="str",
            required=name == "outgroup",
            help="queries: name, index, idx:, name:, or ~regex; multiple "
            "queries select their MRCA",
        )
        if name == "outgroup":
            selection.add_argument(
                "--root-dist",
                type=float,
                metavar="float",
                help="distance above the selected node, within its edge [API "
                "default placement]",
            )
        else:
            selection.add_argument(
                "--min-dist",
                type=float,
                metavar="float",
                default=1e-12,
                help="regularization floor for MAD scoring; original lengths "
                "are retained [1e-12]",
            )
    if name == "dlc":
        mapping = p.add_argument_group("Species Mapping")
        mapping.add_argument(
            "--species-tree",
            required=True,
            metavar="path",
            help="rooted species tree; gene and species trees cannot both read stdin",
        )
        source = mapping.add_mutually_exclusive_group()
        source.add_argument(
            "--imap",
            type=Path,
            metavar="path",
            help="headerless gene/species table; first two columns are used",
        )
        source.add_argument(
            "--delim",
            metavar="str",
            help="regex delimiter for extracting species names from gene labels",
        )
        mapping.add_argument(
            "--imap-sep",
            default=SUPPRESS,
            metavar="str",
            help="column delimiter for --imap [\\t]; requires --imap",
        )
        mapping.add_argument(
            "--delim-idxs",
            type=int,
            nargs="+",
            default=SUPPRESS,
            metavar="int",
            help="split-token indices to keep; requires --delim [all]",
        )
        mapping.add_argument(
            "--delim-join",
            default=SUPPRESS,
            metavar="str",
            help="joiner for split tokens; requires --delim [_]",
        )
        weights = p.add_argument_group("Scoring")
        for label, default in (
            ("duplications", 3.0),
            ("losses", 1.0),
            ("coalescences", 0.0),
        ):
            weights.add_argument(
                f"--weight-{label}",
                type=float,
                default=default,
                metavar="float",
                help=f"nonnegative weight on {label} [{default:g}]",
            )
    features = p.add_argument_group("Feature Handling")
    features.add_argument(
        "-e",
        "--edge-features",
        nargs="+",
        metavar="str",
        help="additional features to treat as edges; stored ownership is "
        "honored automatically",
    )
    if name in {"mad", "dlc"}:
        reporting = p.add_argument_group("Reporting")
        reporting.add_argument(
            "--stats", action="store_true", help="print summary statistics to stderr"
        )
        reporting.add_argument(
            "--store-scores",
            action="store_true",
            help=f"save {name.upper()} and {name.upper()}_root_prob edge features",
        )
    if name in {"mad", "dlc"}:
        reporting.add_argument(
            "-p",
            "--prefix",
            metavar="str",
            help="prefix saved score names with str_; requires --store-scores",
        )
        reporting.add_argument(
            "--overwrite-features",
            action="store_true",
            help="replace score fields and metadata; requires --store-scores",
        )
    discovery = p.add_argument_group("Discovery")
    schema = type("RootSchema", (SchemaAction,), {"data_format": method_record(name)})
    discovery.add_argument(
        "--schema",
        action=schema,
        nargs=0,
        help="show method schema without reading trees",
    )
    add_help_option(p)


def method_record(name):
    """Serializable method contracts shared by help discovery and schemas."""
    records = {
        "outgroup": {
            "defaults": {"root_dist": None},
            "restrictions": [
                "queries must identify a valid outgroup split",
                "finite nonnegative root_dist within selected edge",
            ],
            "placement": (
                "bisect a new edge; retain an "
                "existing root unless root_dist is supplied"
            ),
        },
        "midpoint": {
            "defaults": {},
            "restrictions": [
                "at least two tips",
                "finite nonnegative informative lengths",
                "clock-like rates and contemporaneous tips",
            ],
            "placement": "halfway along the longest tip path",
        },
        "mad": {
            "defaults": {"min_dist": 1e-12, "store_scores": False},
            "api_store_scores_default": True,
            "restrictions": [
                "at least three tips and binary underlying topology",
                "finite nonnegative informative lengths",
                "finite positive min_dist",
                "additive lengths and contemporaneous tips",
            ],
            "placement": "optimize ancestor deviation globally or on a selected edge",
            "statistics": [
                "minimal_ancestor_deviation",
                "root_ambiguity_index",
                "root_clock_coefficient_of_variation",
            ],
        },
        "dlc": {
            "defaults": {
                "store_scores": False,
                "weight_duplications": 3.0,
                "weight_losses": 1.0,
                "weight_coalescences": 0.0,
            },
            "restrictions": [
                "at least three gene tips; rooted species tree",
                "unique gene and species tip labels; complete mapping",
                "finite nonnegative weights and gene lengths",
            ],
            "placement": "bisect the best edge; ties use clock CV then candidate index",
            "statistics": [
                "best_edge_idx",
                "best_score",
                "n_candidates",
                "n_tied_best",
            ],
            "index_reference": "unrooted search tree, not returned tree",
        },
        "unroot": {
            "defaults": {},
            "restrictions": [
                "cannot collapse a binary root with only two tips",
                "removed root node data and stem are not retained",
            ],
            "placement": "combine the binary root split into one edge",
        },
    }
    record = {
        "method": name,
        "description": METHODS[name],
        "output": "metadata-preserving Newick",
        "units": "input branch-length units",
        **records[name],
    }
    if name in {"mad", "dlc"}:
        record.update(
            generated_features=[name.upper(), name.upper() + "_root_prob"],
            association="edge",
            weights="descriptive weights, not posterior probabilities",
            collisions=(
                "attributes and metadata declarations "
                "require prefix or explicit overwrite"
            ),
            prefix="optional PREFIX_; requires store_scores",
            overwrite_features=False,
        )
    if name in {"outgroup", "mad"}:
        record["selectors"] = ["name", "integer index", "idx:", "name:", "~regex"]
        record["selection"] = "MRCA/outgroup split; resolve on original tree"
    return record
