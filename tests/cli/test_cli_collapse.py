"""Public collapse command: selection, portable output, and failure isolation."""

import io
import json
import shlex
import sys

import pytest

import toytree
from toytree.cli._node_data import portable_newick
from toytree.cli.main import main

TREE = "((a:1,b:2)A:0,(c:3,d:4)B:2,(e:5,f:6)C:3)R:7;"


def invoke(*args):
    """Run the public command with shell-safe arguments."""
    return main(shlex.join(["collapse", *map(str, args)]))


def fixture():
    """Create separate explicit, short, weak, and missing-support candidates."""
    return toytree.tree(TREE, internal_labels="name").set_node_data(
        "support", {"A": 70, "B": 40}
    )


@pytest.mark.parametrize(
    "args,query,dist,support",
    [
        (["-n", "B"], ["B"], None, None),
        (["-s", "70"], [], None, 70),
        (["-d", "2"], [], 2, None),
        (["-n", "C", "-s", "70", "-d", "0.1"], ["C"], 0.1, 70),
        (["-s", "-5"], [], None, -5),
        (["-d", "0"], [], 0, None),
    ],
)
def test_python_parity_and_disabled_thresholds(args, query, dist, support, capsys):
    """CLI criteria match public calls with omitted thresholds disabled."""
    tree = fixture()
    expected = tree.mod.collapse_nodes(*query, min_dist=dist, min_support=support)
    assert invoke("-i", portable_newick(tree), *args, "--stats") == 0
    captured = capsys.readouterr()
    assert captured.out == portable_newick(expected)
    assert (
        captured.err == f"Collapsed {tree.nnodes - expected.nnodes} internal nodes.\n"
    )


@pytest.mark.parametrize(
    "queries", [["A", "B"], ["6", "idx:7"], ["name:A", "~^[AB]$", "A"]]
)
def test_selectors_union_original_indices_and_overlap(queries, capsys):
    """Resolve individual nodes once and deduplicate overlapping selectors."""
    assert invoke("-i", TREE, "-I", "name", "-n", *queries, "--stats") == 0
    captured = capsys.readouterr()
    tree = toytree.tree(captured.out)
    assert {n.name for n in tree[tree.ntips :]} == {"C", "R"}
    assert tree.get_tip_labels() == list("abcdef")
    assert "Collapsed 2" in captured.err


def test_numeric_and_duplicate_names(capsys):
    """Explicit names disambiguate numeric labels and match duplicates."""
    text = "((a,b)'0':1,(c,d)'0':2,e)R;"
    assert invoke("-i", text, "-I", "name", "-n", "name:0", "--stats") == 0
    out = capsys.readouterr()
    assert "Collapsed 2" in out.err
    assert toytree.tree(out.out).nnodes == 6
    assert invoke("-i", text, "-I", "name", "-n", "0") == 1
    out = capsys.readouterr()
    assert not out.out and "tips" in out.err


@pytest.mark.parametrize("selector", ["a", "R", "idx:-1", "absent", "~nomatch", "~.*"])
def test_rejected_selectors_leave_destination(selector, tmp_path, capsys):
    """Invalid explicit selections never publish or replace output."""
    dest = tmp_path / "out.nwk"
    dest.write_text("unchanged")
    assert invoke("-i", TREE, "-I", "name", "-n", selector, "-o", dest) == 1
    out = capsys.readouterr()
    assert not out.out and out.err
    assert dest.read_text() == "unchanged"


def test_requires_selection_before_reading(monkeypatch, capsys):
    """Bare collapse fails before inspecting or consuming stdin."""

    class NoRead:
        def isatty(self):
            raise AssertionError("input must not be accessed")

    monkeypatch.setattr(sys, "stdin", NoRead())
    assert invoke() == 1
    out = capsys.readouterr()
    assert not out.out and "requires --nodes" in out.err


@pytest.mark.parametrize(
    "args", [["-s", "nan"], ["-s", "inf"], ["-d", "-1"], ["-d", "inf"], ["-n"]]
)
def test_parser_rejects_invalid_thresholds(args, capsys):
    """Reject nonfinite thresholds, negative distances, and empty queries."""
    with pytest.raises(SystemExit) as exc:
        invoke(*args)
    assert exc.value.code == 2
    assert not capsys.readouterr().out


@pytest.mark.parametrize("nexus", [False, True])
def test_stdin_stdout_and_same_path(nexus, tmp_path, monkeypatch, capsys):
    """Portable Newick and NEXUS inputs work through streams and same-path edits."""
    tree = fixture().set_node_data(
        "habitat",
        default="wet",
        metadata={"type": "categorical", "state_labels": ("dry", "wet")},
    )
    text = tree.write(
        features=set(tree.features) - {"idx", "height"},
        include_metadata=True,
        nexus=nexus,
    )
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(text.encode())))
    assert invoke("-i", "-", "-s", "70", "-o", "-") == 0
    out = capsys.readouterr()
    assert not out.err
    result = toytree.tree(out.out)
    assert result.feature_metadata == tree.feature_metadata
    path = tmp_path / "same.nwk"
    path.write_text(text)
    assert invoke("-i", path, "-s", "70", "-o", path) == 0
    assert not capsys.readouterr().out
    assert path.read_text() == out.out


def test_multitree_first_warning(capsys):
    """Use the first record and keep the warning off stdout."""
    assert invoke("-i", "((a,b),c);(x,y);", "-d", "0") == 0
    captured = capsys.readouterr()
    assert toytree.tree(captured.out).get_tip_labels() == list("abc")
    assert "first" in captured.err.lower()


@pytest.mark.parametrize("failure", ["serialization", "publication"])
def test_failures_preserve_files_and_clean_stdout(
    failure, tmp_path, monkeypatch, capsys
):
    """Serialization and publication failures leave destinations unchanged."""
    from toytree.cli import _node_data, _tree_transport

    dest = tmp_path / "existing.nwk"
    dest.write_text("original bytes")
    if failure == "serialization":
        tree = fixture()
        tree[0].unsupported = object()
        monkeypatch.setattr(_tree_transport, "read_tree_auto", lambda *a, **k: tree)
    else:

        def fail(*a, **k):
            raise OSError("publication failed")

        monkeypatch.setattr(_node_data.os, "replace", fail)
    assert invoke("-i", TREE, "-d", "0", "-o", dest, "--stats") == 1
    out = capsys.readouterr()
    assert not out.out and "Error:" in out.err and "Collapsed" not in out.err
    assert dest.read_text() == "original bytes"
    assert list(tmp_path.iterdir()) == [dest]


def test_draw_and_plain_export_pipeline(tmp_path, capsys):
    """Collapsed tree output feeds drawing and plain Newick export."""
    assert invoke("-i", portable_newick(fixture()), "-s", "70") == 0
    text = capsys.readouterr().out
    graphic = tmp_path / "collapsed.svg"
    assert (
        main(
            shlex.join(
                ["draw", "-i", text, "--edge-labels", "support", "-o", str(graphic)]
            )
        )
        == 0
    )
    assert "<svg" in graphic.read_text()
    capsys.readouterr()
    assert main(shlex.join(["io", "-i", text, "-x"])) == 0
    plain = capsys.readouterr().out
    assert "TOYTREE" not in plain
    assert toytree.tree(plain).nnodes == 9


def test_help_schema_and_prefix(capsys):
    """Keep framed help, lightweight defaults, and unambiguous prefixes."""
    with pytest.raises(SystemExit) as exc:
        main("col -h")
    assert exc.value.code == 0
    help_text = capsys.readouterr().out
    for phrase in (
        "| collapse:",
        "union",
        "root-to-tip",
        "stored units",
        "Examples",
        "--min-support float",
        "cli-trees/#collapse-internal-branches",
    ):
        assert phrase in help_text
    with pytest.raises(SystemExit):
        invoke("--schema")
    schema = json.loads(capsys.readouterr().out)
    assert schema["command"] == "collapse"
    opts = {item["destination"]: item for item in schema["options"]}
    assert opts["min_dist"]["default"] is None
    assert opts["min_support"]["default"] is None
    with pytest.raises(SystemExit) as exc:
        main("co -h")
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "collapse" in err and "consensus" in err and "ambiguous" in err
