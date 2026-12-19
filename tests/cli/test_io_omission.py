"""Selective plain and metadata-preserving exports omit only requested data."""

import math
import shlex
from unittest.mock import patch

import pytest
from conftest import metadata_bytes

import toytree
from toytree.cli.main import main


@pytest.fixture
def source(tmp_path):
    """Include root lengths, support on tips, duplicate names, and edge metadata."""
    tree = toytree.tree("(('a b':0.125,a:2.5)90:3.75,a:4.5)100:0.625;")
    tree = tree.set_node_data("support", {0: 77})
    tree = tree.set_node_data("score", default=2, metadata={"association": "edge"})
    tree = tree.set_node_data("group", default="01", metadata={"notes": {"x": "y"}})
    tree = tree.set_node_data("support", metadata={"notes": {"method": "bootstrap"}})
    path = tmp_path / "input.nwk"
    path.write_bytes(metadata_bytes(tree))
    return tree, path


@pytest.mark.parametrize("nexus", [False, True])
@pytest.mark.parametrize("no_support", [False, True])
@pytest.mark.parametrize("no_lengths", [False, True])
@pytest.mark.parametrize("long_flags", [False, True])
def test_plain_export_modes(source, capsys, nexus, no_support, no_lengths, long_flags):
    """Independent omissions retain topology, child order, and remaining fields."""
    tree, path = source
    args = ["io", "-i", str(path), "-x"]
    if no_support:
        args.append("--no-support" if long_flags else "-s")
    if no_lengths:
        args.append("--no-lengths" if long_flags else "-l")
    if nexus:
        args.append("--nexus")
    assert main(shlex.join(args)) == 0
    out = capsys.readouterr().out
    assert "[" not in out.replace("[&R]", "").replace("[&U]", "")
    if no_lengths:
        assert ":" not in out
    restored = toytree.tree(out)
    assert restored.get_tip_labels() == tree.get_tip_labels()
    for a, b in zip(tree, restored):
        assert [c.idx for c in a.children] == [c.idx for c in b.children]
        expected_dist = (0.0 if b.is_root() else 1.0) if no_lengths else a.dist
        assert b.dist == expected_dist
        if no_support or b.is_leaf():
            assert math.isnan(b.support)
        else:
            assert b.support == a.support
    assert "score" not in restored.features
    assert "group" not in restored.features


@pytest.mark.parametrize("mode", [[], ["-m"], ["--nexus"]])
def test_support_omission_removes_annotations_and_schema(source, capsys, mode):
    """Neither terminal support nor support metadata can restore omitted values."""
    tree, path = source
    assert main(shlex.join(["io", "-i", str(path), "-s", *mode])) == 0
    out = capsys.readouterr().out
    restored = toytree.tree(out)
    assert all(math.isnan(n.support) for n in restored)
    assert "support" not in restored.feature_metadata
    assert "support=" not in out
    assert [n.dist for n in restored] == [n.dist for n in tree]
    assert all(n.score == 2 for n in restored)
    if "-m" not in mode:
        assert restored.feature_metadata["score"] == tree.feature_metadata["score"]
        assert all(n.group == "01" for n in restored)


def test_length_omission_preserves_node_metadata(tmp_path, capsys):
    """Metadata output may omit lengths without resurrecting dist or height."""
    tree = toytree.tree("((a:2,b:3)90:4,c:5)100:6;")
    tree = tree.set_node_data(
        "group", {0: "01", 1: None}, metadata={"notes": {"source": "lab"}}
    )
    tree = tree.set_node_data("name", {3: "Inner", 4: "Root"})
    tree = tree.set_node_data("dist", metadata={"notes": {"units": "time"}})
    path = tmp_path / "node-data.nwk"
    path.write_bytes(metadata_bytes(tree))
    assert main(shlex.join(["io", "-i", str(path), "-l"])) == 0
    restored = toytree.tree(capsys.readouterr().out)
    assert restored[-2].support == 90
    assert restored[-1].support == 100
    assert [n.dist for n in restored] == [1, 1, 1, 1, 0]
    assert "dist" not in restored.feature_metadata
    assert [n.name for n in restored] == [n.name for n in tree]
    assert restored[0].group == "01" and restored[1].group is None
    assert restored.feature_metadata["group"] == tree.feature_metadata["group"]


@pytest.mark.parametrize("mode", [[], ["-m"], ["-s"]])
def test_length_omission_rejects_loss_of_edge_data(source, tmp_path, capsys, mode):
    """Retain ownership validation and leave output unchanged on failure."""
    _, path = source
    dest = tmp_path / "keep.nwk"
    dest.write_text("keep")
    assert main(shlex.join(["io", "-i", str(path), "-o", str(dest), "-l", *mode])) == 1
    result = capsys.readouterr()
    assert not result.out
    assert "-x -l" in result.err
    assert dest.read_text() == "keep"


def test_length_omission_rejects_loss_of_terminal_support(tmp_path, capsys):
    """Tip support needs an edge comment and must not silently disappear."""
    tree = toytree.tree("(a,b);").set_node_data("support", {0: 99})
    path = tmp_path / "tips.nwk"
    path.write_bytes(metadata_bytes(tree))
    assert main(shlex.join(["io", "-i", str(path), "-l"])) == 1
    assert "edge annotations" in capsys.readouterr().err
    assert main(shlex.join(["io", "-i", str(path), "-l", "-s"])) == 0
    assert all(math.isnan(n.support) for n in toytree.tree(capsys.readouterr().out))


@pytest.mark.parametrize("flag,feature", [("-s", "support"), ("-l", "dist")])
def test_omissions_cannot_be_reintroduced_as_label_suffix(
    source, capsys, flag, feature
):
    """Contradictory suffix options fail before output."""
    _, path = source
    assert (
        main(
            shlex.join(["io", "-i", str(path), flag, "--write-single-feature", feature])
        )
        == 1
    )
    result = capsys.readouterr()
    assert not result.out and "conflicts" in result.err


def test_export_does_not_mutate_loaded_tree(source, capsys):
    """Export omission changes serialization rather than the parsed source."""
    tree, path = source
    before = metadata_bytes(tree)
    with patch("toytree.cli._tree_transport.read_tree_auto", return_value=tree):
        assert main(shlex.join(["io", "-i", str(path), "-x", "-s", "-l"])) == 0
    assert capsys.readouterr().out == "(('a b',a),a);\n"
    assert metadata_bytes(tree) == before
