#!/usr/bin/env python

"""CLI subparser definitions.

This module defines only argparse setup for CLI subcommands. It intentionally
avoids importing non-CLI toytree runtime modules so top-level `-h` screens stay
fast. Command execution is delegated at runtime from `main.py`.
"""

from __future__ import annotations

import re
from argparse import (
    SUPPRESS,
    ArgumentParser,
    RawDescriptionHelpFormatter,
    _SubParsersAction,
)
from pathlib import Path
from tempfile import gettempdir
from textwrap import dedent
from typing import Any

from ._help_links import workflow_help
from ._subparser_helpers import parse_bool, parse_bool_or_feature, parse_node_mask

TMPDIR = gettempdir()
SINGLE_TREE_INPUT_HELP = "tree input: file/path/url/newick; '-' or piped stdin"


class SingleMetavarHelpFormatter(RawDescriptionHelpFormatter):
    """Render optional args as '-x, --long VALUE' (single metavar copy)."""

    def add_argument(self, action):
        if isinstance(action, _SubParsersAction) and action.help is not SUPPRESS:
            for subaction in self._iter_indented_subactions(action):
                length = len(self._format_action_invocation(subaction))
                self._action_max_length = max(
                    self._action_max_length, length + self._current_indent
                )
            self._add_item(self._format_action, [action])
            return
        super().add_argument(action)

    def _format_action(self, action):
        if isinstance(action, _SubParsersAction):
            return "".join(
                self._format_action(subaction)
                for subaction in self._iter_indented_subactions(action)
            )
        return super()._format_action(action)

    def _format_action_invocation(self, action):
        if not action.option_strings:
            return super()._format_action_invocation(action)
        if action.nargs == 0:
            return ", ".join(action.option_strings)
        default = self._get_default_metavar_for_optional(action)
        args = self._format_args(action, default)
        return f"{', '.join(action.option_strings)} {args}"


def _formatter(width: int, max_help_position: int):
    """Return formatter factory configured for consistent single-metavar help."""
    return lambda prog: SingleMetavarHelpFormatter(
        prog,
        width=width,
        max_help_position=max_help_position,
    )


NEGATIVE_CAL_QUERY_PREFIX = "__toytree_negidx__"


def normalize_calibration_argv(argv: list[str]) -> list[str]:
    """Protect calibration tokens like '-1=10' from argparse option parsing."""
    out: list[str] = []
    in_cal_block = False
    for tok in argv:
        if tok in {"-c", "--calibrations"}:
            in_cal_block = True
            out.append(tok)
            continue

        if tok.startswith("--calibrations="):
            value = tok.split("=", 1)[1]
            if re.match(r"^-\d+=", value):
                value = NEGATIVE_CAL_QUERY_PREFIX + value[1:]
                out.append(f"--calibrations={value}")
            else:
                out.append(tok)
            in_cal_block = False
            continue

        if in_cal_block:
            if tok.startswith("-") and (not re.match(r"^-\d+=", tok)):
                in_cal_block = False
                out.append(tok)
                continue
            if re.match(r"^-\d+=", tok):
                out.append(NEGATIVE_CAL_QUERY_PREFIX + tok[1:])
            else:
                out.append(tok)
            continue
        out.append(tok)
    return out


def _parse_int_or_str(value: str):
    """Parse token as int when possible, else return as str."""
    try:
        return int(value)
    except ValueError:
        return value


def string_or_stdin_parse(intree: str) -> str:
    """Return raw tree arg as entered (supports '-' stdin marker)."""
    return intree


def _set_handler(parser: ArgumentParser, handler: str) -> None:
    """Attach runtime handler import path to a command parser."""
    parser.set_defaults(_handler=handler)
    parser.epilog = parser.epilog.rstrip() + workflow_help(parser.prog.split()[-1])


def get_parser_get_node_data(parser=None):
    """Compatibility parser; new workflows use get-data."""
    from ._node_data_cli import get_data_parser

    return get_data_parser(parser, command="get-node-data")


def get_parser_set_node_data(parser=None):
    """Compatibility parser preserving historical flag meanings."""
    from ._node_data_cli import get_data_parser

    return get_data_parser(parser, command="set-node-data")


def get_parser_io(parser=None):
    """Return the lightweight tree export parser."""
    from ._io_cli import get_parser

    return get_parser(parser)


def get_parser_draw(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the grouped drawing parser without importing plotting modules."""
    from ._figure_cli import (
        finite_float,
        nonnegative_float,
        nonnegative_number_or_feature,
        positive_int,
        scale,
    )

    kwargs = dict(
        prog="draw",
        usage="draw [options]",
        help="render styled tree figures in graphic formats",
        formatter_class=_formatter(120, 48),
        description=dedent(
            """
            -------------------------------------------------------------------
            | draw: render styled tree figures
            -------------------------------------------------------------------
            | Style a tree using layouts, presets, labels, and node/edge features.
            | Export HTML, SVG, PDF, or PNG and optionally open the saved graphic.
            | Use --spec to generate JSON for annotate commands and render.
            | Choose an output with -o, -f, --open, or --spec; input may be piped.
            | Edge labels default to internal edges, showing equal root support once.
            -------------------------------------------------------------------
            """
        ),
        epilog="Examples\n--------\n"
        + "\n".join(
            [
                "$ toytree draw -i TRE.nwk -o tree.svg",
                "$ toytree draw -i TRE.nwk -o tree.pdf --open",
                "$ toytree draw -i TRE.nwk -f svg > tree.svg",
                "$ toytree draw -i TRE.nwk -o circle.svg --layout c --tip-labels-align",
                "$ toytree draw -i TRE.nwk -o nodes.svg -nl idx -L font-size=12px fill=red",
                "$ toytree draw -i TRE.nwk -o support.svg " "-el support -elf '{:.0f}'",
                "$ toytree draw -i TRE.nwk -o rates.svg " "-ec rate -ecm BlueRed",
                "$ toytree draw -i TRE.nwk --spec "
                "| toytree annotate node-markers --show internal "
                "| toytree render -o annotated.svg",
            ]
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

    io_group = p.add_argument_group(title="Input / Output")
    io_group.add_argument(
        "-i",
        "--input",
        type=str,
        metavar="path",
        help=SINGLE_TREE_INPUT_HELP,
    )
    io_group.add_argument(
        "-I",
        "--internal-labels",
        type=str,
        metavar="str",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )
    io_group.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="path",
        help="save graphic or JSON; '-' writes stdout; cannot replace input",
    )
    io_group.add_argument(
        "-f",
        "--format",
        type=str.lower,
        metavar="str",
        choices=["html", "svg", "pdf", "png"],
        default=None,
        help="html/svg/pdf/png; overrides suffix; default is suffix or pdf",
    )
    io_group.add_argument(
        "--open",
        action="store_true",
        help="open saved graphic; without -o, retain a temporary file",
    )
    io_group.add_argument(
        "--spec",
        action="store_true",
        help="write figure JSON to stdout or exact -o path; excludes -f/--open",
    )

    layout_group = p.add_argument_group(title="Layout / Canvas")
    layout_group.add_argument(
        "-la",
        "--layout",
        type=str,
        metavar="str",
        help="r/l/u/d; c/c90/c0-180: circle/fan; un: unrooted; reject typos",
    )
    layout_group.add_argument(
        "-ts",
        "--tree-style",
        type=str.lower,
        metavar="str",
        choices=list("nrcsobpdu"),
        help="base preset: n/r/c/s/o/b/p/d/u; flags override it",
    )
    layout_group.add_argument(
        "-e",
        "--ladderize",
        action="store_true",
        help="ladderize tree before drawing",
    )
    layout_group.add_argument(
        "-wi",
        "--width",
        type=positive_int,
        metavar="int",
        help="canvas width in pixels (positive)",
    )
    layout_group.add_argument(
        "-he",
        "--height",
        type=positive_int,
        metavar="int",
        help="canvas height in pixels (positive)",
    )
    layout_group.add_argument(
        "-pa",
        "--padding",
        type=nonnegative_float,
        metavar="float",
        help="canvas padding in pixels (zero or greater)",
    )
    layout_group.add_argument(
        "-sb",
        "--scale-bar",
        type=scale,
        metavar="bool|factor",
        nargs="?",
        const=True,
        help="show a scale bar; true/false or positive numeric factor",
    )
    layout_group.add_argument(
        "-ue",
        "--use-edge-lengths",
        type=parse_bool,
        metavar="bool",
        nargs="?",
        const=True,
        help="use branch lengths; false uses cladogram spacing",
    )
    layout_group.add_argument(
        "--root-stem",
        type=parse_bool,
        metavar="bool",
        nargs="?",
        const=True,
        help="show/hide an existing root stem (true/false)",
    )
    layout_group.add_argument("--label", metavar="str", help="figure label")

    node_group = p.add_argument_group(title="Nodes")
    node_group.add_argument(
        "-nm",
        "--node-mask",
        type=parse_node_mask,
        metavar="mask",
        help="true hides all; false shows all; tuple: tips,internal,root (0/1)",
    )
    node_group.add_argument(
        "-ns",
        "--node-sizes",
        type=nonnegative_number_or_feature,
        metavar="value",
        nargs="+",
        help="nonnegative size, per-node sizes, or numeric feature",
    )
    node_group.add_argument(
        "-nc",
        "--node-colors",
        type=str,
        metavar="str",
        nargs="+",
        help="color, per-node colors, or feature name",
    )
    node_group.add_argument(
        "-ncm",
        "--node-colormap",
        metavar="str",
        help="colormap for the feature given to --node-colors",
    )
    node_group.add_argument(
        "-nmk",
        "--node-markers",
        metavar="str",
        nargs="+",
        help="marker shape or per-node shapes (e.g., o, s, ^)",
    )
    node_group.add_argument(
        "-nh",
        "--node-hover",
        type=parse_bool_or_feature,
        metavar="bool|feature",
        nargs="?",
        const=True,
        help="HTML hover data: true/false or feature name",
    )
    node_group.add_argument(
        "-N",
        "--node-style",
        type=str,
        metavar="style",
        nargs="+",
        help="marker CSS key=value entries (e.g., stroke=black)",
    )
    node_group.add_argument(
        "-nl",
        "--node-labels",
        type=parse_bool_or_feature,
        metavar="bool|feature",
        nargs="?",
        const=True,
        help="label feature; true uses indices, false hides labels",
    )
    node_group.add_argument(
        "-nlf",
        "--node-labels-format",
        metavar="fmt",
        help="explicit brace format for node feature; errors are reported",
    )
    node_group.add_argument(
        "-L",
        "--node-labels-style",
        type=str,
        metavar="style",
        nargs="+",
        help="node-label CSS key=value entries (e.g., font-size=12)",
    )

    edge_group = p.add_argument_group(title="Edges")
    edge_group.add_argument(
        "-et",
        "--edge-type",
        type=str,
        metavar="str",
        choices=["p", "c", "b"],
        help="p: square corners; c: straight segments; b: curves",
    )
    edge_group.add_argument(
        "-ew",
        "--edge-widths",
        type=nonnegative_number_or_feature,
        metavar="value",
        nargs="+",
        help="nonnegative width, per-node widths, or numeric feature",
    )
    edge_group.add_argument(
        "-ec",
        "--edge-colors",
        type=str,
        metavar="str",
        nargs="+",
        help="color, per-node colors, or feature name",
    )
    edge_group.add_argument(
        "-ecm",
        "--edge-colormap",
        metavar="str",
        help="colormap for the feature given to --edge-colors",
    )
    edge_group.add_argument(
        "-E",
        "--edge-style",
        type=str,
        metavar="style",
        nargs="+",
        help="branch CSS key=value entries (e.g., stroke-width=2)",
    )
    edge_group.add_argument(
        "-el",
        "--edge-labels",
        type=parse_bool_or_feature,
        metavar="bool|feature",
        nargs="?",
        const=True,
        help="label feature; true uses child indices, false hides labels",
    )
    edge_group.add_argument(
        "-elf",
        "--edge-labels-format",
        metavar="fmt",
        help="explicit brace format for edge feature (e.g., '{:.0f}')",
    )
    edge_group.add_argument(
        "-EL",
        "--edge-labels-style",
        metavar="style",
        nargs="+",
        help="edge-label CSS key=value entries (e.g., baseline-shift=8)",
    )
    edge_group.add_argument(
        "-em",
        "--edge-mask",
        type=parse_node_mask,
        metavar="mask",
        help="labels only: true hides all; false shows all; tips,internal,root as 0/1",
    )
    edge_group.add_argument(
        "-EA",
        "--edge-align-style",
        metavar="style",
        nargs="+",
        help="aligned-tip guide CSS key=value entries (e.g., stroke=gray)",
    )

    tip_group = p.add_argument_group(title="Tip Labels")
    tip_group.add_argument(
        "-tl",
        "--tip-labels",
        type=parse_bool_or_feature,
        metavar="bool|feature",
        nargs="?",
        const=True,
        help="label feature; true uses names, false hides labels",
    )
    tip_group.add_argument(
        "-ta",
        "--tip-labels-align",
        type=parse_bool,
        metavar="bool",
        nargs="?",
        const=True,
        help="align tip labels (true/false); default follows preset",
    )
    tip_group.add_argument(
        "-tc",
        "--tip-labels-colors",
        type=str,
        metavar="str",
        nargs="+",
        help="color, per-tip colors, or feature name",
    )
    tip_group.add_argument(
        "-tcm",
        "--tip-labels-colormap",
        metavar="str",
        help="colormap for the feature given to --tip-labels-colors",
    )
    tip_group.add_argument(
        "-tla",
        "--tip-labels-angles",
        type=finite_float,
        metavar="deg",
        nargs="+",
        help="rotation in degrees: one angle or per-tip angles",
    )
    tip_group.add_argument(
        "-tlf",
        "--tip-labels-format",
        metavar="fmt",
        help="format selected tip feature (e.g., '{:.2f}')",
    )
    tip_group.add_argument(
        "-T",
        "--tip-labels-style",
        type=str,
        metavar="style",
        nargs="+",
        help="tip-label CSS key=value entries (e.g., font-size=12)",
    )

    options_group = p.add_argument_group(title="Options")
    options_group.add_argument(
        "--schema",
        action="store_true",
        help="print drawing argument JSON schema without reading a tree",
    )
    options_group.add_argument(
        "-h",
        "--help",
        action="help",
        default=SUPPRESS,
        help="show this help message and exit",
    )
    _set_handler(p, "toytree.cli.cli_draw:run_draw")
    return p


def get_parser_view(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return parser for view command."""
    from ._node_data_cli import SchemaAction
    from ._view import CONTRACT

    class ViewSchemaAction(SchemaAction):
        data_format = {"preview": "text", "pass_through": "metadata-newick"}
        contract = CONTRACT

    kwargs = dict(
        prog="view",
        usage="view [options]",
        help="print tree as unicode or ASCII text",
        formatter_class=_formatter(120, 44),
        description=dedent(
            """
            -------------------------------------------------------------------
            | view: print a tree as unicode or ASCII text
            -------------------------------------------------------------------
            | Inspect tree structure in the terminal as Unicode or ASCII text,
            | with optional tip-feature columns and highlighted node selections.
            | Add --pass-through to preview on stderr while forwarding the
            | metadata-preserving Newick tree to draw or another tree command.
            -------------------------------------------------------------------
            """
        ),
        epilog=dedent(
            """
            Examples
            --------
            $ toytree view -i tree.nwk --ascii
            $ toytree view -i tree.nwk -f idx dist --feature-format 'dist={:.2f}'
            $ toytree view -i tree.nwk -n idx:0 --heavy 'support>95' --heavier
            $ toytree rtree random-topology -n 20 | toytree view --ladderize
            $ toytree view -i tree.nwk --pass-through | toytree draw -o figure.svg
            $ toytree view -i tree.nwk --pass-through -o preview.txt > forwarded.nwk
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

    io_group = p.add_argument_group(title="Input / Output")
    io_group.add_argument(
        "-i",
        "--input",
        type=str,
        metavar="path",
        help=SINGLE_TREE_INPUT_HELP,
    )
    io_group.add_argument(
        "-I",
        "--internal-labels",
        type=str,
        metavar="str",
        help="parse internal newick labels as this feature (overrides auto-detect)",
    )

    io_group.add_argument(
        "-o",
        "--output",
        metavar="path",
        help="save UTF-8 preview; '-' means stdout; cannot replace input tree",
    )
    io_group.add_argument(
        "--pass-through",
        action="store_true",
        help="forward tree to stdout; preview to stderr or --output",
    )

    render_group = p.add_argument_group(title="Rendering")
    render_group.add_argument(
        "-w",
        "--width",
        type=int,
        metavar="int",
        help="target width >1; labels may overflow; maximum 1,000,000 cells",
    )
    render_group.add_argument(
        "-a",
        "--ascii",
        dest="charset",
        action="store_const",
        const="ascii",
        default="unicode",
        help="use ASCII instead of Unicode line drawing",
    )
    render_group.add_argument(
        "-e",
        "--ladderize",
        action="store_true",
        help="ladderize clades for display only",
    )
    render_group.add_argument(
        "-tl",
        "--tip-labels",
        type=parse_bool_or_feature,
        metavar="bool|feature",
        nargs="?",
        const=True,
        default=True,
        help="show tip labels (true/false) or use a tip feature [true]",
    )
    render_group.add_argument(
        "-ue",
        "--use-edge-lengths",
        type=parse_bool,
        metavar="bool",
        nargs="?",
        const=True,
        default=True,
        help="use edge lengths (true/false) [true]; false aligns tips",
    )
    render_group.add_argument(
        "-y",
        "--heavy",
        type=str,
        metavar="selector",
        help=("highlight scalar matches, e.g. 'support>95' or 'group=A'"),
    )
    render_group.add_argument(
        "-Y",
        "--heavier",
        action="store_true",
        help="stronger glyphs; requires --heavy or --highlight-nodes",
    )

    data_group = p.add_argument_group(title="Features and selection")
    data_group.add_argument(
        "-f",
        "--features",
        nargs="+",
        metavar="feature",
        help="tip feature columns, in the requested order",
    )
    data_group.add_argument(
        "--feature-format",
        action="append",
        metavar="feature=fmt",
        default=[],
        help="brace format, e.g. 'dist={:.2f}'; unique displayed column (repeatable)",
    )
    data_group.add_argument(
        "--tip-labels-format",
        metavar="fmt",
        help="format the primary label, e.g. '{:.2f}'",
    )
    data_group.add_argument(
        "--missing",
        default="",
        metavar="str",
        help="display text for absent or missing scalar values [blank]",
    )
    data_group.add_argument(
        "-n",
        "--highlight-nodes",
        nargs="+",
        metavar="query",
        help=(
            "incoming branches: idx:, name:, index, name, ~regex; union with --heavy"
        ),
    )

    options_group = p.add_argument_group(title="Options")
    options_group.add_argument(
        "--schema",
        action=ViewSchemaAction,
        nargs=0,
        help="print argument schema without loading a tree",
    )
    options_group.add_argument(
        "-h",
        "--help",
        action="help",
        default=SUPPRESS,
        help="show this help message and exit",
    )

    _set_handler(p, "toytree.cli.cli_view:run_view")
    return p


def get_parser_root(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the nested rooting command parser."""
    from ._root_cli import get_parser_root as build_parser

    return build_parser(parser)


def get_parser_collapse(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the lightweight collapse parser."""
    from ._collapse_cli import get_parser

    return get_parser(parser)


def get_parser_prune(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the lightweight pruning parser."""
    from ._prune_cli import get_parser

    return get_parser(parser)


def get_parser_distance(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the lightweight two-tree distance parser."""
    from ._distance_cli import get_parser

    return get_parser(parser)


def get_parser_make_ultrametric(parser=None):
    """Return the lightweight ultrametric parser."""
    from ._ultrametric_cli import get_parser

    return get_parser(parser)


def get_parser_anc_state(parser=None):
    """Build the lightweight nested ancestral-state parser."""
    from ._anc_state_cli import get_parser_anc_state as build

    return build(parser)


def get_parser_consensus(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the lightweight consensus parser."""
    from ._consensus_cli import get_parser

    return get_parser(parser)


def get_parser_rtree(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the nested tree-simulation command parser."""
    from ._rtree_cli import get_parser_rtree as build_parser

    return build_parser(parser)


def get_parser_relabel(parser: ArgumentParser | None = None) -> ArgumentParser:
    """Return the lightweight relabel parser."""
    from ._relabel_cli import get_parser

    return get_parser(parser)


def register_subparsers(parent: Any) -> None:
    """Register all command parsers on a subparser parent in display order."""
    from ._node_data_cli import get_data_parser

    for command in (
        "set-data",
        "load-data",
        "get-data",
        "set-node-data",
        "get-node-data",
    ):
        get_data_parser(parent, command=command)
    get_parser_io(parent)
    get_parser_view(parent)
    get_parser_draw(parent)
    from ._figure_cli import register_figure_parsers

    register_figure_parsers(parent)
    get_parser_rtree(parent)
    get_parser_root(parent)
    get_parser_prune(parent)
    get_parser_collapse(parent)
    get_parser_distance(parent)
    get_parser_make_ultrametric(parent)
    get_parser_anc_state(parent)
    get_parser_consensus(parent)
    get_parser_relabel(parent)
