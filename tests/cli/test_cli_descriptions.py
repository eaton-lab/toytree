"""Help introductions explain command semantics, output, and useful workflows."""

import argparse
import re

import pytest

from toytree.cli.main import setup_parsers


def command_parsers():
    """Collect canonical and compatibility routes without scientific imports."""

    def walk(parser, path):
        yield path, parser
        for action in parser._actions:
            if isinstance(action, argparse._SubParsersAction):
                for name, child in action.choices.items():
                    yield from walk(child, (*path, name))

    return dict(walk(setup_parsers(), ()))


PARSERS = command_parsers()


@pytest.mark.parametrize("path", [path for path in PARSERS if path])
def test_introductions_keep_frames_examples_and_focused_prose(path):
    """Render every route with the existing layout and without editorial boilerplate."""
    parser = PARSERS[path]
    text = parser.format_help()
    assert "\n| " in text
    assert "Examples\n--------" in text
    assert "no transport flag needed" not in text
    assert "each method has its own options and examples" not in text
    assert "each has its own options and examples" not in text
    assert "%(prog)" not in text
    assert "Workflow and example inputs\n" in text
    assert text.count("https://eaton-lab.org/toytree/") == 1


@pytest.mark.parametrize("path", [path for path in PARSERS if path])
def test_help_examples_use_the_installed_entrypoint(path):
    """Copying a command or pipeline must not require nonexistent executables."""
    examples = PARSERS[path].epilog
    assert not re.search(r"^\$ (?!toytree |cat )", examples, re.M)
    assert not re.search(r" \| (?!toytree )", examples)


@pytest.mark.parametrize(
    "path, destination",
    [
        (("io",), "cli-trees/#export-for-other-tools"),
        (("load-data",), "cli-data/#load-values-and-declare-interpretation"),
        (("annotate", "node-pies"), "cli-figures/#show-ancestral-probabilities"),
        (("annotate", "edge-pies"), "cli-figures/#show-ancestral-probabilities"),
        (("annotate", "node-bars"), "cli-figures/#intervals-and-tip-paths"),
        (("annotate", "tip-paths"), "cli-figures/#intervals-and-tip-paths"),
        (("anc-state", "conjunctive"), "cli-analysis/#export-branch-groups-for-hyphy"),
        (("root", "mad"), "cli-trees/#root-and-subset"),
    ],
)
def test_specialized_help_targets_relevant_workflows(path, destination):
    """Direct users to the task section instead of the former monolithic guide."""
    assert PARSERS[path].epilog.endswith(destination)


@pytest.mark.parametrize(
    "path, concepts",
    [
        (
            ("rtree", "bd-process"),
            (
                "stopping rule",
                "per lineage",
                "surviving",
                "--complete",
                "metadata-preserving Newick",
                "draw",
                "io -x",
            ),
        ),
        (
            ("rtree", "bd-conditioned"),
            ("crown age", "origin age", "root distance", "Newick"),
        ),
        (
            ("rtree", "coalescent-tree"),
            ("gene copies", "individuals", "generations", "Newick"),
        ),
        (
            ("rtree", "simulate-branch-rates"),
            ("durations", "substitutions", "rate", "get-data", "draw"),
        ),
        (("root", "midpoint"), ("clock-like", "contemporaneous", "Newick", "view")),
        (
            ("root", "unroot"),
            ("tip-to-tip distances", "removed root", "metadata", "Newick"),
        ),
        (("draw",), ("SVG", "JSON", "--spec", "annotate", "render")),
        (("render",), ("draw --spec", "saved order", "SVG", "checks")),
        (("view",), ("tip-feature", "highlighted", "stderr", "Newick")),
        (
            ("get-data",),
            ("table", "state order", "--long", "JSON", "load-data --from-json"),
        ),
        (("load-data",), ("matching values", "--replace", "Newick", "set-data")),
        (
            ("set-data",),
            ("unspecified values", "probability vectors", "Newick", "get-data"),
        ),
        (("distance",), ("numeric value", "table", "JSON")),
        (("consensus",), ("split frequency", "Newick", "support", "get-data")),
    ],
)
def test_introductions_identify_outputs_and_relevant_next_steps(path, concepts):
    """Keep important assumptions, output types, and consumers visible in the banner."""
    description = PARSERS[path].description
    for concept in concepts:
        assert concept in description


def test_prune_uses_cli_semantics_and_valid_examples():
    """Explain pruning through supported CLI flags rather than Python syntax."""
    parser = PARSERS[("prune",)]
    assert "prune([" not in parser.description
    assert "--not-preserve-dists" in parser.description
    assert "--preserve-dists" not in parser.epilog
    assert "--require-root" in parser.description
    assert "common ancestor" in parser.description


def test_reconstruction_help_distinguishes_scientific_results():
    """Describe the actual scientific results and uncertainty for each method."""
    pic = PARSERS[("anc-state", "pic")].description
    assert "reconstruction table" in pic
    assert "fit diagnostics" not in pic
    assert "without a fitted model or intervals" in pic
    threshold = PARSERS[("anc-state", "threshold")].description
    assert "credible intervals" in threshold
    assert "simulation error" in threshold
    assert "--storage-path separately" in threshold
    pgls = PARSERS[("anc-state", "pgls")].description
    assert "{response}_anc" in pgls
    assert "prediction diagnostics" in pgls
    for path, parser in PARSERS.items():
        if len(path) == 2 and path[0] == "anc-state":
            assert "metadata-preserving Newick" in parser.description
            assert "--results-dir" in parser.description


@pytest.mark.parametrize(
    "method, concept",
    [
        ("node-labels", "defaults to indices"),
        ("edge-labels", "bifurcating root"),
        ("node-markers", "selected nodes"),
        ("edge-markers", "child nodes"),
        ("tip-text", "text track"),
        ("tip-markers", "aligned"),
        ("tip-tiles", "categories"),
        ("tip-bars", "bar"),
        ("edges", "all edges"),
        ("legend", "categorical"),
        ("color-scale", "numeric map"),
        ("tree-scale", "requires no source"),
        ("mark-scale", "data coordinates"),
    ],
)
def test_annotation_help_describes_the_layer_and_specification_workflow(
    method, concept
):
    """Explain each layer and the figure-specification input/output contract."""
    description = PARSERS[("annotate", method)].description
    assert concept in description
    assert "draw --spec" in description
    assert "updated JSON" in description
    assert "render" in description
    if method in {"legend", "color-scale", "mark-scale"}:
        assert "--source" in description


def test_hidden_method_aliases_share_the_revised_help():
    """Retain canonical descriptions on compatibility routes."""
    for old, new in (
        ("birth-death-process", "bd-process"),
        ("birth-death-conditioned-tree", "bd-conditioned"),
    ):
        assert PARSERS[("rtree", old)] is PARSERS[("rtree", new)]
