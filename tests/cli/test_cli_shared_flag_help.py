#!/usr/bin/env python

"""Regression tests for shared tree-flag help text."""

from __future__ import annotations

import pytest

from toytree.cli import subparsers

HELP_INPUT = "tree input: file/path/url/newick; '-' or piped stdin"
HELP_OUTPUT = "optional output path; default writes to stdout"
HELP_OUTPUT_DRAW = (
    "save graphic or JSON; '-' writes stdout; cannot replace input"
)
HELP_INTERNAL = "parse internal newick labels as this feature (overrides auto-detect)"
HELP_EXCLUDE = "plain Newick: omit feature comments; retain labels and branch lengths"


def root_outgroup_parser():
    """Return the method parser that owns shared root flags."""
    parser = subparsers.get_parser_root()
    return next(a for a in parser._actions if a.dest == "method").choices["outgroup"]


def anc_ctmc_parser():
    parser = subparsers.get_parser_anc_state()
    return next(a for a in parser._actions if a.dest == "method").choices["ctmc"]


def _help_text(parser, option: str) -> str:
    """Return help text for one option string from an argparse parser."""
    for action in parser._actions:
        if option in action.option_strings:
            return action.help
    raise AssertionError(f"option {option} not found")


def _has_option(parser, option: str) -> bool:
    """Return True if parser defines option string."""
    return any(option in action.option_strings for action in parser._actions)


def _is_required(parser, option: str) -> bool:
    """Return argparse required flag for one option string."""
    for action in parser._actions:
        if option in action.option_strings:
            return bool(getattr(action, "required", False))
    raise AssertionError(f"option {option} not found")


@pytest.mark.parametrize(
    "parser_factory, expected",
    [
        (
            subparsers.get_parser_get_node_data,
            {"-i": HELP_INPUT, "-o": HELP_OUTPUT, "-I": HELP_INTERNAL},
        ),
        (
            subparsers.get_parser_set_node_data,
            {
                "-i": HELP_INPUT,
                "-o": HELP_OUTPUT,
                "-I": HELP_INTERNAL,
            },
        ),
        (
            subparsers.get_parser_io,
            {
                "-i": HELP_INPUT,
                "-o": HELP_OUTPUT + "; '-' also writes to stdout",
                "-I": HELP_INTERNAL,
                "-x": HELP_EXCLUDE,
            },
        ),
        (
            subparsers.get_parser_view,
            {"-i": HELP_INPUT, "-I": HELP_INTERNAL},
        ),
        (
            subparsers.get_parser_draw,
            {"-i": HELP_INPUT, "-o": HELP_OUTPUT_DRAW, "-I": HELP_INTERNAL},
        ),
        (
            root_outgroup_parser,
            {
                "-i": HELP_INPUT,
                "-o": HELP_OUTPUT + "; '-' also writes to stdout",
                "-I": HELP_INTERNAL,
            },
        ),
        (
            subparsers.get_parser_prune,
            {
                "-i": HELP_INPUT,
                "-o": "output path (atomic replacement); default or '-' writes to stdout",
                "-I": HELP_INTERNAL,
            },
        ),
        (
            subparsers.get_parser_make_ultrametric,
            {
                "-i": HELP_INPUT,
                "-o": "output tree path; default or '-' writes to stdout",
                "-I": HELP_INTERNAL,
            },
        ),
        (
            anc_ctmc_parser,
            {
                "-i": HELP_INPUT,
                "-o": "tree output path; '-' or omitted writes to stdout",
                "-I": HELP_INTERNAL,
            },
        ),
        (
            subparsers.get_parser_relabel,
            {
                "-i": HELP_INPUT,
                "-o": "output path (atomic replacement); default or '-' writes to stdout",
                "-I": HELP_INTERNAL,
            },
        ),
    ],
)
def test_single_tree_parsers_use_shared_flag_help(parser_factory, expected):
    """Single-tree command parsers should use shared help text."""
    parser = parser_factory()
    for option, text in expected.items():
        assert _help_text(parser, option) == text


@pytest.mark.parametrize(
    "parser_factory",
    [
        subparsers.get_parser_get_node_data,
        subparsers.get_parser_set_node_data,
        subparsers.get_parser_io,
        subparsers.get_parser_view,
        subparsers.get_parser_draw,
        root_outgroup_parser,
        subparsers.get_parser_prune,
        subparsers.get_parser_make_ultrametric,
        anc_ctmc_parser,
        subparsers.get_parser_relabel,
    ],
)
def test_single_tree_parsers_make_input_optional(parser_factory):
    """Single-tree commands should allow implicit stdin when -i is omitted."""
    parser = parser_factory()
    assert not _is_required(parser, "-i")


def test_get_node_data_internal_labels_in_input_output_group():
    """get-node-data should list -I in Input / Output section."""
    help_text = subparsers.get_parser_get_node_data().format_help()
    io_idx = help_text.index("Input / Output:")
    i_idx = help_text.index("-I, --internal-labels", io_idx)
    options_idx = help_text.index("Options:")
    assert io_idx < i_idx < options_idx


def test_get_node_data_separator_and_human_readable_in_formatting_group():
    """get-node-data should list -s/-H under Formatting section."""
    help_text = subparsers.get_parser_get_node_data().format_help()
    fmt_idx = help_text.index("Formatting:")
    opt_idx = help_text.index("Options:")
    s_idx = help_text.index("-s, --separator", fmt_idx)
    h_idx = help_text.index("-H, --human-readable", fmt_idx)
    n_idx = help_text.index("-N, --index-by-name", fmt_idx)
    assert fmt_idx < s_idx < opt_idx
    assert fmt_idx < h_idx < opt_idx
    assert fmt_idx < n_idx < opt_idx


def test_distance_parser_does_not_define_internal_labels_option():
    """Distance should not expose --internal-labels."""
    parser = subparsers.get_parser_distance()
    assert not _has_option(parser, "--internal-labels")


@pytest.mark.parametrize(
    "parser_factory",
    [
        subparsers.get_parser_get_node_data,
        subparsers.get_parser_set_node_data,
        subparsers.get_parser_io,
        subparsers.get_parser_view,
        subparsers.get_parser_draw,
        root_outgroup_parser,
        subparsers.get_parser_prune,
        subparsers.get_parser_distance,
        subparsers.get_parser_make_ultrametric,
        anc_ctmc_parser,
        subparsers.get_parser_consensus,
        subparsers.get_parser_rtree,
        subparsers.get_parser_relabel,
    ],
)
def test_cli_parsers_do_not_define_log_level_flags(parser_factory):
    """CLI parsers should not expose removed log-level flags."""
    parser = parser_factory()
    if parser_factory is subparsers.get_parser_io:
        action = next(a for a in parser._actions if "-l" in a.option_strings)
        assert action.dest == "no_lengths"
        assert "--no-lengths" in action.option_strings
    elif parser_factory is subparsers.get_parser_make_ultrametric:
        action = next(a for a in parser._actions if "-l" in a.option_strings)
        assert action.dest == "lam"
        assert "--lam" in action.option_strings
    else:
        assert not _has_option(parser, "-l")
    assert not _has_option(parser, "--log-level")


def test_draw_output_controls_are_grouped_together():
    """Keep format/open/spec beside the output path and ladderizing in layout."""
    help_text = subparsers.get_parser_draw().format_help()
    io_idx = help_text.index("Input / Output:")
    layout_idx = help_text.index("Layout / Canvas:")
    nodes_idx = help_text.index("Nodes:")
    for flag in ("-o, --output", "-f, --format", "--open", "--spec"):
        assert io_idx < help_text.index(flag, io_idx) < layout_idx
    assert layout_idx < help_text.index("-e, --ladderize", layout_idx) < nodes_idx


def test_view_charset_and_ascii_in_rendering_group():
    """View should list text-rendering options under Rendering."""
    help_text = subparsers.get_parser_view().format_help()
    input_idx = help_text.index("Input / Output:")
    render_idx = help_text.index("Rendering:")
    options_idx = help_text.index("Options:")
    ascii_idx = help_text.index("-a, --ascii", render_idx)
    ladderize_idx = help_text.index("-e, --ladderize", render_idx)
    heavy_idx = help_text.index("--heavy", render_idx)
    heavier_idx = help_text.index("--heavier", render_idx)
    assert input_idx < render_idx < options_idx
    for flag in ("-i, --input", "-o, --output", "--pass-through"):
        assert input_idx < help_text.index(flag, input_idx) < render_idx
    data_idx = help_text.index("Features and selection:")
    for flag in ("-f, --features", "-n, --highlight-nodes"):
        assert data_idx < help_text.index(flag, data_idx) < options_idx
    assert render_idx < ascii_idx < options_idx
    assert render_idx < ladderize_idx < options_idx
    assert render_idx < heavy_idx < options_idx
    assert render_idx < heavier_idx < options_idx


@pytest.mark.parametrize(
    "parser_factory",
    [
        subparsers.get_parser_view,
        subparsers.get_parser_draw,
        subparsers.get_parser_set_node_data,
        subparsers.get_parser_make_ultrametric,
    ],
)
def test_single_tree_input_help_stays_on_one_line(parser_factory):
    """Representative single-tree parsers should not wrap the -i help line."""
    parser = parser_factory()
    lines = parser.format_help().splitlines()
    matches = [line for line in lines if "-i, --input" in line]
    assert matches, parser_factory.__name__
    assert HELP_INPUT in matches[0]


def test_set_node_data_table_flags_grouped_under_from_table():
    """set-node-data should list table args under a dedicated From Table section."""
    help_text = subparsers.get_parser_set_node_data().format_help()
    io_idx = help_text.index("Input / Output:")
    mode_idx = help_text.index("Mode:")
    table_idx = help_text.index("From Table:")
    option_idx = help_text.index("Options:")
    assert io_idx < mode_idx < table_idx < option_idx
    assert "--table " in help_text[table_idx:option_idx]
    assert "--table-sep " in help_text[table_idx:option_idx]
    assert "--table-query-column " in help_text[table_idx:option_idx]
    assert "--table-query-regex" not in help_text
    assert subparsers.get_parser_set_node_data().parse_args(
        ["--table", "data.tsv", "--table-query-regex"]
    ).table_query_regex
    assert "--table-headers " in help_text[table_idx:option_idx]
    assert "--table-allow-unmatched" in help_text[table_idx:option_idx]


def test_set_node_data_examples_use_from_table_term():
    """set-node-data examples should use From Table terminology."""
    help_text = subparsers.get_parser_set_node_data().format_help()
    assert "From Table:" in help_text
    assert "DataFrame mode" not in help_text


def test_rtree_method_help_lists_all_options():
    """The overview groups methods without mixing their options."""
    from toytree.cli._rtree_cli import FUNCTIONS

    help_text = subparsers.get_parser_rtree().format_help()
    assert all(method in help_text for method in FUNCTIONS)
    assert "Topologies and shapes:" in help_text
    assert "Time trees:" in help_text
    assert "Branch rates:" in help_text
    assert "--method" not in help_text


def test_rtree_birth_death_help_lists_explicit_process_and_age_options():
    """Process stops and conditioned ages have independent help pages."""
    parser = subparsers.get_parser_rtree()
    methods = next(action for action in parser._actions if action.dest == "method")
    process = methods.choices["bd-process"].format_help()
    conditioned = methods.choices["bd-conditioned"].format_help()
    assert "--stop-time float" in process and "--stop-ntips int" in process
    assert "--crown-age" not in process
    assert "--crown-age float" in conditioned and "--origin-age float" in conditioned
    assert "--stop-time" not in conditioned


def test_json_output_flags_present_for_reporting_commands():
    """Reporting/model-summary parsers should expose --json."""
    for parser_factory in (
        subparsers.get_parser_get_node_data,
        subparsers.get_parser_distance,
        subparsers.get_parser_make_ultrametric,
    ):
        parser = parser_factory()
        assert _has_option(parser, "--json")


def test_anc_state_uses_stats_and_results_instead_of_json_stderr():
    parser = anc_ctmc_parser()
    assert not _has_option(parser, "--json")
    assert _has_option(parser, "--stats")
    assert _has_option(parser, "--results-dir")
