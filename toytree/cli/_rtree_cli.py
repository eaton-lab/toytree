"""Lightweight nested parsers for the public tree-simulation API."""

import json
from argparse import (
    SUPPRESS,
    ArgumentParser,
    BooleanOptionalAction,
)
from pathlib import Path

from ._nested_cli import (
    MethodAction as _MethodAction,
)
from ._nested_cli import (
    add_help_option as _help_option,
)
from ._nested_cli import (
    help_kwargs,
)
from ._node_data_cli import SchemaAction
from ._rtree_registry import method_record
from .subparsers import SingleMetavarHelpFormatter

METHOD_GROUPS = {
    "Topologies and shapes": {
        "random-topology": "sample a Yule or PDA topology with unit edge lengths",
        "unittree": "sample a Yule topology and scale to an ultrametric tree",
        "imbtree": "create a maximally imbalanced ultrametric tree",
        "baltree": "create a maximally balanced ultrametric tree",
    },
    "Time trees": {
        "bd-process": "simulate births and deaths until a time or extant-tip stop",
        "bd-conditioned": (
            "sample a birth-death tree with fixed tip count and crown or origin age"
        ),
        "coalescent-tree": "sample a Kingman genealogy of contemporaneous gene copies",
    },
    "Branch rates": {
        "simulate-branch-rates": "convert branch durations to expected substitutions",
    },
}

# Only these explicitly registered public functions can be dispatched.
FUNCTIONS = {
    name: name.replace("-", "_") for group in METHOD_GROUPS.values() for name in group
}
FUNCTIONS.update(
    {
        "bd-process": "birth_death_process",
        "bd-conditioned": "birth_death_conditioned_tree",
    }
)
METHOD_ALIASES = {
    "birth-death-process": "bd-process",
    "birth-death-conditioned-tree": "bd-conditioned",
}
RATE_MODELS = (
    "strict",
    "discrete",
    "uncorrelated-lognormal",
    "autocorrelated-lognormal",
)
RATE_PIPELINE = (
    "toytree rtree unittree -n 20 --treeheight 5 --seed 123 \\\n"
    "    | toytree rtree simulate-branch-rates \\\n"
    "        --model uncorrelated-lognormal --mean-rate 0.01 --sigma 0.5 --seed "
    "456 \\\n"
    "    | toytree draw --edge-colors rate --edge-colormap Blues -o figure.svg"
)


class _HelpFormatter(SingleMetavarHelpFormatter):
    """Group the method overview without repeating a list of choices."""

    def add_argument(self, action):
        if isinstance(action, _MethodAction):
            entries = {item.dest: item for item in action._get_subactions()}
            for title, names in METHOD_GROUPS.items():
                self.start_section(title)
                for name in names:
                    super().add_argument(entries[name])
                self.end_section()
            return
        super().add_argument(action)


def _help_kwargs(prog, summary, details, examples):
    return help_kwargs(prog, summary, details, examples, formatter=_HelpFormatter)


def _arg(group, name, kind, help_text, *, default=SUPPRESS, **kwargs):
    """Use lowercase type hints and let omitted arguments use API defaults."""
    flags = kwargs.pop("flags", ("--" + name.replace("_", "-"),))
    group.add_argument(
        *flags,
        dest=name,
        type=kind,
        default=default,
        metavar={int: "int", float: "float", str: "str"}[kind],
        help=help_text,
        **kwargs,
    )


def _bool(group, name, default, help_text, *, flag=None):
    legacy_flag = "--" + name.replace("_", "-")
    group.add_argument(
        flag or legacy_flag,
        dest=name,
        action=BooleanOptionalAction,
        default=SUPPRESS,
        help=f"{help_text} [{str(default).lower()}]",
    )
    if flag and flag != legacy_flag:
        group.add_argument(
            legacy_flag,
            dest=name,
            action=BooleanOptionalAction,
            default=SUPPRESS,
            help=SUPPRESS,
        )


def show_help(args):
    """Print the method overview for bare rtree without runtime imports."""
    if args.json and not args.list:
        raise ValueError("--json requires --list")
    if args.list:
        records = [method_record(name) for name in FUNCTIONS]
        if args.json:
            print(
                json.dumps(
                    {
                        "kind": "toytree.rtree-methods",
                        "schema_version": 1,
                        "methods": records,
                    },
                    indent=2,
                )
            )
        else:
            for record in records:
                print(f"{record['method']}: {record['description']}")
                print(f"  Units: {record['units']}")
        return
    args._rtree_parser.print_help()


def get_parser_rtree(parent=None):
    """Build a standalone or registered nested rtree parser."""
    kwargs = _help_kwargs(
        "rtree",
        "simulate tree topologies, time trees, and branch rates",
        [
            "Generate topologies or time trees, "
            "or add branch rates to an existing tree.",
            "Topology methods control tree shape; time-tree models simulate ancestry.",
            "Supply the sample size or stopping rule required by the selected method.",
            "Output is metadata-preserving Newick for further analysis or drawing.",
            "Pipe to view for a terminal preview, draw for a figure, or io for export.",
        ],
        [
            "toytree rtree random-topology -n 10 --seed 123 | toytree view",
            "toytree rtree bd-process --help",
            "toytree rtree --list --json",
            RATE_PIPELINE,
        ],
    )
    kwargs["usage"] = "rtree method [options]"
    p = (
        parent.add_parser("rtree", help="simulate trees and branch rates", **kwargs)
        if parent is not None
        else ArgumentParser(**kwargs)
    )
    p.set_defaults(_handler="toytree.cli._rtree_cli:show_help", _rtree_parser=p)
    methods = p.add_subparsers(
        dest="method", title="Methods", metavar="method", action=_MethodAction
    )
    for group in METHOD_GROUPS.values():
        for name, summary in group.items():
            _add_method(methods, name, summary)
    # Resolve older method spellings to the canonical parser without listing
    # aliases in the overview or repeating their descriptions.
    for alias, canonical in METHOD_ALIASES.items():
        methods.choices[alias] = methods.choices[canonical]
    discovery = p.add_argument_group("Discovery")
    discovery.add_argument(
        "--list", action="store_true", help="list simulation methods and units"
    )
    discovery.add_argument(
        "--json",
        action="store_true",
        help="structured method discovery; requires --list",
    )
    _help_option(p)
    return p


def _add_method(methods, name, summary):
    rate = name == "simulate-branch-rates"
    process = name == "bd-process"
    conditioned = name == "bd-conditioned"
    shape = name in {"unittree", "imbtree", "baltree"}
    coal = name == "coalescent-tree"
    details = []
    if rate:
        details += [
            "Input lengths are durations; output lengths are expected substitutions.",
            "Save simulated rates and original durations as features on the tree.",
            "Lognormal models require sigma; discrete requires category rates.",
            "Discrete rates are absolute: mean-rate must remain 1 and sigma omitted.",
            "Return metadata-preserving Newick; pipe to draw to color edges by rate,",
            "or get-data to inspect the saved rate and time features.",
            "Positive root stems are converted too; an absent stem stays zero.",
            "Choose the root first: later edits do not recalculate these records.",
            "Existing output names require --prefix or explicit --overwrite-features.",
        ]
        examples = [
            RATE_PIPELINE,
            "toytree rtree simulate-branch-rates -i TIME.nwk --model strict "
            "--mean-rate 0.01",
            "toytree rtree simulate-branch-rates -i TIME.nwk --model discrete \\\n"
            "    --category-rates 0.01 0.1 --category-weights 0.8 0.2 --seed "
            "123 -o RATES.nwk",
            "toytree rtree simulate-branch-rates -i TIME.nwk --model strict "
            "--mean-rate 0.01 --prefix trial -o TRIAL.nwk",
            "toytree rtree simulate-branch-rates --schema",
        ]
    elif process:
        details += [
            "Choose a time or extant-tip stopping rule for the forward simulation.",
            "Rates are per lineage per time unit; branch lengths measure time.",
            "Return a metadata-preserving Newick tree of surviving lineages,",
            "or retain extinct lineages and the event history with --complete.",
            "Pipe to draw to visualize the tree, or io -x to export plain Newick.",
        ]
        examples = [
            "toytree rtree bd-process --stop-ntips 25 -b 1 -d 0.2 " "--seed 7 --stats",
            "toytree rtree bd-process --stop-time 3 -d 0.5 \\\n"
            "    --no-survive --complete --seed 7 -o HISTORY.nwk",
        ]
    elif conditioned:
        details += [
            "Lengths and ages share time units; rates are inverse time.",
            "Fix the tip count and exactly one of crown age and origin age.",
            "Only surviving lineages are reconstructed; extinct tips are absent.",
            "Origin conditioning retains the unobserved stem as the root distance.",
            "Return metadata-preserving Newick; pipe to draw for a figure or",
            "io -x for a plain Newick tree with branch lengths and the root stem.",
        ]
        examples = [
            f"toytree rtree {name} -n 25 --crown-age 4 -b 1 -d 0.2 --seed 7",
            f"toytree rtree {name} -n 25 --origin-age 5 --seed 7 -o TREE.nwk",
        ]
    elif coal:
        details += [
            "Sample size counts gene copies; Ne counts individuals.",
            "Branch lengths are generations; ploidy defaults to 2.",
            "Return the genealogy as metadata-preserving Newick for downstream",
            "analysis; pipe to draw to visualize it or io -x for plain Newick.",
        ]
        examples = [f"toytree rtree {name} -n 16 --Ne 500 --seed 7 -o TREE.nwk"]
    elif shape:
        details += [
            "All tips are contemporaneous; lengths use arbitrary time units,",
            "scaled to the requested tree height.",
            "Use these trees as controlled shapes for examples and method comparisons.",
            "Return metadata-preserving Newick; pipe to rtree simulate-branch-rates",
            "to add rate variation, or draw to visualize the tree.",
        ]
        examples = [
            f"toytree rtree {name} -n 20 --treeheight 5 --seed 123 | toytree view"
        ]
    else:
        details += [
            "Yule and PDA describe topology distributions, not time processes.",
            "All ordinary edges have length 1; the root stem has length 0.",
            "Return metadata-preserving Newick; pipe to view to inspect the topology",
            "or io -x -s -l to export topology alone, without support or lengths.",
        ]
        examples = [f"toytree rtree {name} -n 20 --model pda --seed 123 | toytree view"]
    p = methods.add_parser(
        name, help=summary, **_help_kwargs(f"rtree {name}", summary, details, examples)
    )
    p.set_defaults(_handler="toytree.cli.cli_rtree:run_rtree", method=name)
    io = p.add_argument_group("Input / Output")
    if rate:
        io.add_argument(
            "-i",
            "--input",
            metavar="path",
            help="tree input: file/path/url/newick; '-' or piped stdin",
        )
        io.add_argument(
            "-I",
            "--internal-labels",
            metavar="str",
            help="parse internal newick labels as this feature (overrides auto-detect)",
        )
    io.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        help="optional output path; default writes to stdout; '-' also writes "
        "to stdout",
    )
    if process:
        io.add_argument(
            "--complete",
            action="store_true",
            help="write complete history including extinct lineages",
        )
        io.add_argument(
            "--stats", action="store_true", help="print process statistics to stderr"
        )
    model = p.add_argument_group("Model" if rate or process else "Sampling")
    if not (rate or process):
        _arg(
            model,
            "nsample" if coal else "ntips",
            int,
            "number of sampled gene copies (required)"
            if coal
            else "number of tips (required)",
            flags=("-n", "--nsample" if coal else "--ntips"),
            required=True,
        )
    _arg(model, "seed", int, "random seed", flags=("-s", "--seed"))
    if rate:
        model.add_argument(
            "--model",
            type=lambda text: text.replace("_", "-"),
            choices=RATE_MODELS,
            required=True,
            metavar="str",
            help="strict, discrete, uncorrelated-lognormal, or "
            "autocorrelated-lognormal (required)",
        )
        _arg(
            model,
            "mean_rate",
            float,
            "expected rate in output units per input time unit [1.0]",
        )
        _arg(
            model,
            "sigma",
            float,
            "log-rate SD (uncorrelated) or diffusion SD per sqrt(time) "
            "(autocorrelated)",
        )
        _arg(
            model,
            "category_rates",
            float,
            "positive absolute rates for discrete model (required for discrete)",
            nargs="+",
        )
        _arg(
            model,
            "category_weights",
            float,
            "discrete probabilities, same order as rates, summing to 1 [equal]",
            nargs="+",
        )
    elif name == "random-topology":
        _arg(
            model,
            "model",
            str,
            "topology distribution: yule or pda [yule]",
            choices=("yule", "pda"),
        )
    elif shape:
        _arg(model, "treeheight", float, "root height in arbitrary time units [1.0]")
    elif coal:
        _arg(model, "Ne", float, "effective population size in individuals [100]")
        _arg(model, "ploidy", float, "gene copies per individual [2]")
    if process or conditioned:
        _arg(
            model,
            "birth_rate",
            float,
            "per-lineage birth rate per time unit [1.0]",
            flags=("-b", "--birth-rate"),
        )
        _arg(
            model,
            "death_rate",
            float,
            "per-lineage death rate per time unit [0.0]",
            flags=("-d", "--death-rate"),
        )
        cond = p.add_argument_group(
            "Stopping and Survival" if process else "Conditioning"
        )
        stop = cond.add_mutually_exclusive_group(required=True)
        if process:
            _arg(stop, "stop_time", float, "stop at this observation time")
            _arg(stop, "stop_ntips", int, "stop upon reaching this many extant tips")
            _arg(
                cond,
                "start",
                str,
                "initial lineages: stem (one) or crown (two) [stem]",
                choices=("stem", "crown"),
            )
            _bool(
                cond,
                "condition_on_survival",
                True,
                "restart after total extinction; --no-survive allows extinction",
                flag="--survive",
            )
            _arg(
                cond, "max_restarts", int, "maximum discarded extinct histories [1000]"
            )
            _arg(
                cond, "max_events", int, "maximum events across all attempts [1000000]"
            )
        else:
            _arg(
                stop, "crown_age", float, "fixed age of the most recent common ancestor"
            )
            _arg(
                stop,
                "origin_age",
                float,
                "fixed one-lineage origin age, including the stem",
            )
    if not rate:
        labels = p.add_argument_group("Labels")
        _arg(
            labels,
            "names",
            str,
            "explicit unique tip names; process requires --stop-ntips"
            if process
            else "explicit unique tip names, matching sample size",
            nargs="+",
        )
        labels.add_argument(
            "--shuffle",
            dest="randomize_labels",
            action=BooleanOptionalAction,
            default=SUPPRESS,
            help=(
                "shuffle tip names; --no-shuffle uses index order "
                f"[{str(not shape).lower()}]"
            ),
        )
        labels.add_argument(
            "--randomize-labels",
            dest="randomize_labels",
            action=BooleanOptionalAction,
            default=SUPPRESS,
            help=SUPPRESS,
        )
    if rate:
        features = p.add_argument_group("Feature Handling")
        _arg(
            features,
            "prefix",
            str,
            "prepend PREFIX_ to all six generated feature names",
            flags=("-p", "--prefix"),
        )
        features.add_argument(
            "--overwrite-features",
            action="store_true",
            default=SUPPRESS,
            help="replace this namespace, including stale model-specific features",
        )
    p.set_defaults(
        _rtree_parameters=tuple(
            dict.fromkeys(
                action.dest
                for action in p._actions
                if action.dest
                not in {
                    "input",
                    "internal_labels",
                    "output",
                    "complete",
                    "stats",
                }
            )
        )
    )
    discovery = p.add_argument_group("Discovery")
    schema = type("RtreeSchema", (SchemaAction,), {"data_format": method_record(name)})
    discovery.add_argument(
        "--schema",
        action=schema,
        nargs=0,
        help="show arguments, defaults, units, and feature contracts without running",
    )
    _help_option(p)
