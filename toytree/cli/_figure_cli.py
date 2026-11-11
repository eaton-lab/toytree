"""Lightweight argument definitions for figure pipeline commands."""

import json
import math
from argparse import SUPPRESS, ArgumentTypeError

from ._annotation_descriptions import METHOD_DETAILS as _METHOD_DETAILS
from ._annotation_descriptions import METHOD_HELP as _METHOD_HELP
from ._annotation_options import PLACEMENT, SHORT_OPTIONS, parameter_help
from ._figure_registry import ANNOTATIONS
from ._help_links import workflow_help
from ._subparser_helpers import parse_bool


def value(text):
    """Accept a JSON scalar/array or an unquoted feature/color/name."""
    try:
        return json.loads(text)
    except ValueError:
        return text


def node_query(text):
    """Keep names such as true and null as text; only integers select indices."""
    try:
        return int(text)
    except ValueError:
        return text


def number_or_feature(text):
    """Read a numeric value or a feature name."""
    try:
        return float(text)
    except ValueError:
        return text


def finite_float(text):
    """Parse finite numeric CLI inputs before constructing a figure."""
    result = float(text)
    if not math.isfinite(result):
        raise ArgumentTypeError("expected a finite number")
    return result


def positive_int(text):
    """Parse positive pixel dimensions."""
    result = int(text)
    if result <= 0:
        raise ArgumentTypeError("expected a positive integer")
    return result


def nonnegative_float(text):
    """Parse nonnegative finite sizes and padding."""
    result = finite_float(text)
    if result < 0:
        raise ArgumentTypeError("expected zero or greater")
    return result


def nonnegative_number_or_feature(text):
    """Accept a numeric feature name or a nonnegative finite size."""
    result = number_or_feature(text)
    if isinstance(result, float):
        return nonnegative_float(text)
    return result


def scale(text):
    """Parse a Boolean or positive numeric scale factor."""
    if str(text).lower() in {"true", "false", "yes", "no", "on", "off"}:
        return parse_bool(text)
    result = finite_float(text)
    if result <= 0:
        raise ArgumentTypeError("scale must be positive")
    return result


def _parser(parent, name, summary, details, examples, *, prog=None):
    """Use the same banner, spacing, and examples as the tree commands."""
    from .subparsers import _formatter

    prog = prog or name
    rule = "-" * 67
    return parent.add_parser(
        name,
        prog=prog,
        usage=f"{prog} [options]",
        help=summary,
        add_help=False,
        formatter_class=_formatter(120, 48),
        description=(
            f"{rule}\n| {prog}: {summary}\n{rule}\n"
            + "\n".join(f"| {line}" for line in details)
            + f"\n{rule}"
        ),
        epilog="Examples\n--------\n"
        + "\n".join(f"$ {line}" for line in examples)
        + workflow_help(prog),
    )


def _options(parser, schema_help=None):
    """Place discovery and help options after the command's own groups."""
    group = parser.add_argument_group("Options")
    if schema_help:
        group.add_argument("--schema", action="store_true", help=schema_help)
    group.add_argument(
        "-h",
        "--help",
        action="help",
        default=SUPPRESS,
        help="show this help message and exit",
    )


def add_output(parser):
    """Add grouped specification input and output path options."""
    group = parser.add_argument_group("Input / Output")
    group.add_argument(
        "-i",
        "--input",
        metavar="path",
        help="figure JSON path; '-' or piped stdin",
    )
    group.add_argument(
        "-o",
        "--output",
        metavar="path",
        help="save updated JSON; '-' or omitted writes to stdout",
    )
    return group


def _examples(method, arguments):
    """Include a complete pipeline for methods requiring a source layer."""
    command = f"toytree annotate {method}"
    if method in {"node-pies", "edge-pies"}:
        return [
            "toytree set-data -i TRE.nwk -f probabilities --dtype json "
            "--default '[0.3,0.7]' --type probabilities --state-labels forest "
            "grassland "
            "| toytree draw --spec -o figure.json",
            f"{command} -i figure.json {arguments} -o annotated.json",
            f"{command} -i figure.json -d probabilities -s 18 -cm Set2 -id states "
            "| toytree annotate legend -src states | toytree render -o figure.svg",
            f"{command} --schema",
        ]
    examples = []
    sources = {
        "legend": "tip-tiles --color-feature name --cmap Set2 --id groups",
        "color-scale": "tip-markers --color-feature dist --cmap BlueRed --id values",
        "mark-scale": "tip-bars --data dist --id bars",
    }
    pipeline = "toytree draw -i TRE.nwk --spec"
    if method in sources:
        pipeline += f" | toytree annotate {sources[method]}"
    examples.append(f"{pipeline} -o figure.json")
    examples.append(f"{command} -i figure.json {arguments} -o annotated.json")
    short_arguments = arguments
    for long, short in (
        ("--labels-format", "-lf"),
        ("--color-feature", "-cf"),
        ("--cmap", "-cm"),
        ("--labels", "-l"),
        ("--color", "-c"),
        ("--marker", "-m"),
        ("--size", "-s"),
        ("--show", "-sh"),
        ("--source", "-src"),
        ("--data", "-d"),
        ("--id", "-id"),
    ):
        short_arguments = short_arguments.replace(long + " ", short + " ")
    examples.append(
        f"{pipeline} | {command} {short_arguments} | toytree render -o figure.svg"
    )
    if method == "node-markers":
        examples.append(
            f"{pipeline} | {command} -n idx:0 idx:-1 -c red "
            "| toytree render -o selected.svg"
        )
    examples.append(f"{command} --schema")
    return examples


def register_figure_parsers(parent):
    """Register lazy rendering and nested annotation commands."""
    render = _parser(
        parent,
        "render",
        "render a saved figure specification",
        [
            "Read JSON created by draw --spec or annotate, from -i or stdin.",
            "Reconstruct the embedded tree and apply annotation layers in saved order.",
            "Export SVG, PDF, PNG, or HTML to a saved file or to stdout.",
            "Without -o or --open, graphic bytes are written to stdout.",
            "Use --open to open a saved graphic in its default application.",
            "Tree, data, and annotation checks run before the graphic is published.",
            "Errors are reported on stderr; failed rendering leaves outputs intact.",
        ],
        [
            "toytree draw -i TRE.nwk --spec | toytree render -o figure.svg",
            "toytree draw -i TRE.nwk --spec -o figure.json",
            "toytree render -i figure.json -o figure.pdf",
            "toytree render -i figure.json -f svg > figure.svg",
            "toytree render -i figure.json -o figure.html --open",
            "toytree draw -i TRE.nwk --spec "
            "| toytree annotate node-markers --show internal "
            "| toytree render -o annotated.svg",
        ],
    )
    input_group = render.add_argument_group("Input")
    input_group.add_argument(
        "-i",
        "--input",
        metavar="path",
        help="figure JSON file; '-' or piped stdin (created by draw --spec)",
    )
    output_group = render.add_argument_group("Output")
    output_group.add_argument(
        "-o",
        "--output",
        metavar="path",
        help="save graphic; '-' writes stdout; default is stdout unless --open",
    )
    output_group.add_argument(
        "-f",
        "--format",
        type=str.lower,
        metavar="str",
        choices=["svg", "pdf", "png", "html"],
        help="svg/pdf/png/html; overrides filename suffix; default is suffix or pdf",
    )
    output_group.add_argument(
        "--open",
        action="store_true",
        help="open saved graphic; without -o, retain a temporary file; excludes -o -",
    )
    _options(
        render, "print figure JSON schema without reading input or importing plotting"
    )
    render.set_defaults(_handler="toytree.cli.cli_figure:run_render")
    annotate = _parser(
        parent,
        "annotate",
        "append an annotation to a figure specification",
        [
            "Add labels, markers, tip tracks, edge overlays, legends, or scales to",
            "a JSON figure specification created by draw --spec.",
            "Each command appends a layer and returns updated JSON; pipe through",
            "additional annotate commands, then render to produce the graphic.",
            "Render resolves node queries, feature data, and source-layer "
            "compatibility.",
        ],
        [
            "toytree annotate --list",
            "toytree annotate --list --json",
            "toytree annotate node-labels --help",
            "toytree draw -i TRE.nwk --spec | toytree annotate node-labels "
            "| toytree render -o figure.svg",
        ],
    )
    annotate.usage = "annotate [method] [options]"
    discovery = annotate.add_argument_group("Discovery")
    discovery.add_argument(
        "--list", action="store_true", help="list supported annotation methods"
    )
    discovery.add_argument("--json", action="store_true", help="list methods as JSON")
    annotate.set_defaults(_handler="toytree.cli.cli_figure:run_annotate")
    methods = annotate.add_subparsers(dest="method", title="Methods", metavar="method")
    for method, entry in ANNOTATIONS.items():
        summary, example_args = _METHOD_HELP[method]
        p = _parser(
            methods,
            method,
            summary,
            [
                *_METHOD_DETAILS[method],
                "Read figure JSON from draw --spec or an earlier annotate command.",
                "Return updated JSON for another annotation "
                "or render to export a graphic.",
                "Render checks node matches, data shapes, and source marks.",
            ],
            _examples(method, example_args),
            prog=f"annotate {method}",
        )
        add_output(p)
        layer = p.add_argument_group("Layer")
        layer.add_argument(
            "-id",
            "--id",
            metavar="str",
            help="unique layer ID (generated when omitted)",
        )
        if entry["source"]:
            layer.add_argument(
                "-src",
                "--source",
                metavar="str",
                help="required ID of an earlier annotation to describe",
            )
        if entry["selection"]:
            selection = p.add_argument_group("Selection").add_mutually_exclusive_group()
            selection.add_argument(
                "-sh",
                "--show",
                metavar="str",
                choices=["all", "none", "tips", "internal", "root"],
                help="all/none/tips/internal/root; omitted uses method defaults",
            )
            selection.add_argument(
                "-n",
                "--nodes",
                nargs="+",
                type=node_query,
                metavar="str",
                help="indices, names, idx:int, name:str, or ~regex; union of matches",
            )
        groups = {
            name: p.add_argument_group(name)
            for name in ("Data / Appearance", "Placement", "Text / Axis styling")
        }
        for key, field in entry["parameters"].items():
            opts = {
                "default": SUPPRESS,
                "metavar": "value",
                "help": parameter_help(method, key, field),
            }
            if field["kind"] == "style":
                opts.update(nargs="+", type=str, metavar="key=val")
            elif field["kind"] == "bool":
                opts.update(nargs="?", const=True, type=parse_bool, metavar="bool")
            elif field["kind"] == "integer":
                opts.update(type=int, metavar="int")
            elif field["kind"] == "number":
                opts.update(type=finite_float, metavar="float")
            elif key in {
                "color",
                "colors",
                "bar_min",
                "bar_max",
                "spans",
                "ends",
                "bezier_fractions",
                "hover",
                "size",
                "opacity",
                "angle",
                "width",
                "marker",
                "labels",
                "data",
                "tick_locations",
                "ticks",
                "tick_labels",
                "limits",
                "offset",
                "position",
                "expand_margin",
                "stroke_dasharray",
            }:
                opts.update(nargs="+", type=value)
            else:
                opts.update(type=value, metavar="str")
            if key == "hover" and field["kind"] == "value":
                opts.update(nargs="*", type=value)
            if key == "colors":
                opts.update(type=str)
            if key in {"labels", "color", "colors", "marker", "tick_labels"}:
                opts["metavar"] = "str"
            if key in {"position", "limits"} or (
                key == "offset" and method in {"legend", "color-scale"}
            ):
                opts.update(nargs="+", type=value, metavar="float")
            elif key == "offset":
                opts.update(nargs=None, type=finite_float, metavar="float")
            elif key in {
                "side",
                "orientation",
                "stroke_linecap",
                "stroke_linejoin",
                "text_anchor",
                "trim",
                "label",
                "formatter",
                "font_family",
            }:
                opts.update(type=str)
            group = groups[
                "Placement"
                if key in PLACEMENT
                else "Text / Axis styling"
                if key.endswith("style") or key.startswith(("tick", "show_", "label_"))
                else "Data / Appearance"
            ]
            flags = ["--" + key.replace("_", "-")]
            if key in SHORT_OPTIONS:
                flags.insert(0, SHORT_OPTIONS[key])
            group.add_argument(*flags, **opts)
        formatting = groups["Data / Appearance"]
        if "colors" in entry["parameters"]:
            formatting.add_argument(
                "-cm",
                "--cmap",
                metavar="str",
                help="category colormap; excludes --colors "
                + ("[Spectral]" if method == "node-pies" else "[Set2]"),
            )
        if "color" in entry["parameters"]:
            formatting.add_argument(
                "-cf",
                "--color-feature",
                metavar="str",
                help="tree feature to map to colors; excludes --color",
            )
            formatting.add_argument(
                "-cm",
                "--cmap",
                metavar="str",
                help="colormap for --color-feature, e.g. Set2 or BlueRed",
            )
        if "labels" in entry["parameters"] and method != "legend":
            formatting.add_argument(
                "-lf",
                "--labels-format",
                metavar="fmt",
                help="format string for a label feature, e.g. '{:.0f}'",
            )
        _options(p, "print this method's argument schema")
    _options(annotate)
