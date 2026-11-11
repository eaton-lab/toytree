"""Input label interpretation and output label selection are independent."""

import math
import shlex
from unittest.mock import patch

import pytest
from conftest import metadata_bytes

import toytree
from toytree.cli.main import main
from toytree.cli.subparsers import get_parser_io


def run(capsys, tree, *options):
    """Return one successful CLI export from literal input or a path."""
    assert main(shlex.join(["io", "-i", str(tree), *options])) == 0
    captured = capsys.readouterr()
    assert not captured.err
    return captured.out


@pytest.fixture
def named(tmp_path):
    """Store distinct names, numeric support, and a custom internal feature."""
    tree = toytree.tree("((a:1,b:2)90:3,c:4)100:0;")
    tree = tree.set_node_data("name", {3: "Inner clade", 4: "Root's name"})
    tree = tree.set_node_data("support", {0: 75}, metadata={"notes": {"method": "BS"}})
    tree = tree.set_node_data("clade", {3: "one", 4: "two"})
    path = tmp_path / "tree.nwk"
    path.write_bytes(metadata_bytes(tree))
    return tree, path


def test_input_flag_does_not_select_output_labels(capsys):
    """-I name parses numeric names; -L chooses whether to emit them as labels."""
    text = "((a:1,b:2)001:3,c:4)002:0;"
    assert run(capsys, text, "-I", "name", "-x").strip() == "((a:1,b:2):3,c:4);"
    output = run(capsys, text, "-I", "name", "-x", "-L", "name")
    restored = toytree.tree(output, internal_labels="name")
    assert restored[-2].name == "001"
    assert restored[-1].name == "002"
    assert all(math.isnan(n.support) for n in restored)


def test_output_flag_does_not_reinterpret_input(capsys):
    """Choosing names cannot turn auto-detected numeric support into names."""
    text = "((a:1,b:2)90:3,c:4)100:0;"
    assert run(capsys, text, "-x", "-L", "name").strip() == "((a:1,b:2):3,c:4);"
    assert run(capsys, text, "-x", "-L", "support").strip() == "((a:1,b:2)90:3,c:4)100;"


@pytest.mark.parametrize("flag", ["-L", "--output-internal-labels"])
@pytest.mark.parametrize("nexus", [False, True])
def test_plain_name_export(named, capsys, flag, nexus):
    """Export quoted names and unchanged lengths in Newick and NEXUS."""
    tree, path = named
    output = run(capsys, path, "-x", flag, "name", *(["--nexus"] if nexus else []))
    restored = toytree.tree(output, internal_labels="name")
    assert [n.name for n in restored] == [n.name for n in tree]
    assert [n.dist for n in restored] == [n.dist for n in tree]
    assert all(math.isnan(n.support) for n in restored)
    assert "clade" not in restored.features


@pytest.mark.parametrize("mode", [[], ["-m"], ["--nexus"]])
def test_annotated_name_export_preserves_support(named, capsys, mode):
    """Changing label slots preserves support in edge annotations, even at root 0."""
    tree, path = named
    output = run(capsys, path, "-L", "name", *mode)
    restored = toytree.tree(output)
    assert [n.name for n in restored] == [n.name for n in tree]
    for a, b in zip(tree, restored):
        assert a.support == b.support or math.isnan(a.support) and math.isnan(b.support)
    if "-m" not in mode:
        assert restored.feature_metadata == tree.feature_metadata
        assert metadata_bytes(restored) == metadata_bytes(tree)
    assert restored[-1].support == 100
    assert restored[0].support == 75


@pytest.mark.parametrize("mode", [[], ["-m"], ["-x"], ["-x", "-l"]])
def test_name_selection_with_support_omission(named, capsys, mode):
    """-s omits support rather than suppressing explicitly selected names."""
    tree, path = named
    restored = toytree.tree(run(capsys, path, "-L", "name", "-s", *mode))
    assert [n.name for n in restored] == [n.name for n in tree]
    assert all(math.isnan(n.support) for n in restored)
    assert "support" not in restored.feature_metadata


def test_custom_label_feature_and_input_mapping(capsys):
    """A named input feature can be independently selected for export."""
    out = run(capsys, "((a,b)Alpha,c)Beta;", "-I", "clade", "-L", "clade")
    restored = toytree.tree(out)
    assert restored[-2].clade == "Alpha" and restored[-1].clade == "Beta"
    assert restored[-2].name == "" and restored[-1].name == ""
    assert run(capsys, out, "-x", "-L", "clade", "-l").strip() == "((a,b)Alpha,c)Beta;"


@pytest.mark.parametrize(
    "options",
    [
        ["-L", "support", "-s"],
        ["-L", "dist", "-l"],
        ["-L", "unknown"],
        ["-I", "name", "-L", "name"],
    ],
)
def test_invalid_selection_leaves_destination_unchanged(
    named, capsys, tmp_path, options
):
    """Reject missing labels, omitted values, and conflicts with input metadata."""
    _, path = named
    dest = tmp_path / "keep.nwk"
    dest.write_text("keep")
    assert main(shlex.join(["io", "-i", str(path), "-o", str(dest), *options])) == 1
    result = capsys.readouterr()
    assert not result.out and result.err
    assert dest.read_text() == "keep"


def test_label_selection_does_not_mutate_source(named, capsys):
    """The output selector affects serialization only."""
    tree, path = named
    before = metadata_bytes(tree)
    with patch("toytree.cli._tree_transport.read_tree_auto", return_value=tree):
        run(capsys, path, "-L", "name", "-s")
    assert metadata_bytes(tree) == before


def test_io_help_distinguishes_input_and_output():
    """Separate common input/output controls from advanced syntax customization."""
    parser = get_parser_io()
    actions = {a.dest: a for a in parser._actions}
    assert "parse internal" in actions["internal_labels"].help
    assert "write as internal" in actions["output_internal_labels"].help
    groups = {
        group.title: {a.dest for a in group._group_actions}
        for group in parser._action_groups
    }
    assert groups["Input"] == {"input", "internal_labels", "index"}
    assert {"output_internal_labels", "no_support", "no_lengths", "output"} <= groups[
        "Output"
    ]
    text = parser.format_help()
    assert (
        text.index("Input:")
        < text.index("Output:")
        < text.index("Input Syntax (advanced):")
    )
    assert "Output Formatting (advanced):" in text
    assert text.count("$ toytree") == 7
    assert "-x -L name -o NAMED.nwk" in text
