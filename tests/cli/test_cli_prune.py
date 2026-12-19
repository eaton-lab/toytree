# ruff: noqa: D103
"""Prune modes, discovery, selectors, portable pipelines, and publication safety."""

import io
import json
import shlex
import sys

import pytest

import toytree
from toytree.cli._node_data import portable_newick
from toytree.cli.main import main

TREE = "(((a:1,b:2)AB:3,c:4)ABC:5,(d:6,e:7)DE:8)R:9;"


def invoke(*args):
    return main(shlex.join(["prune", *map(str, args)]))


def tree_fixture():
    return toytree.tree(TREE, internal_labels="name")


@pytest.mark.parametrize(
    "mode,queries",
    [("-n", ["a", "c"]), ("--drop", ["b", "d", "e"]), ("--clade", ["a", "c"])],
)
@pytest.mark.parametrize("include", [False, True])
def test_modes_match_public_api(mode, queries, include, capsys):
    tree = tree_fixture()
    expected = (
        tree.mod.extract_subtree("a", "c", include_stem=include)
        if mode == "--clade"
        else tree.mod.prune("a", "c", include_stem=include)
    )
    assert (
        invoke(
            "-i",
            TREE,
            "-I",
            "name",
            mode,
            *queries,
            *(["--include-stem"] if include else []),
            "--stats",
        )
        == 0
    )
    captured = capsys.readouterr()
    assert captured.out == portable_newick(expected)
    assert (
        captured.err == f"Tips: 5 -> {expected.ntips}; nodes: 9 -> {expected.nnodes}.\n"
    )


@pytest.mark.parametrize("mode,queries", [("-n", ["a", "c"]), ("-d", ["b", "d", "e"])])
@pytest.mark.parametrize("require", [False, True])
@pytest.mark.parametrize("preserve", [False, True])
def test_keep_drop_share_root_and_path_controls(
    mode, queries, require, preserve, capsys
):
    args = (
        (["-r"] if require else []) + ([] if preserve else ["-p"]) + ["--include-stem"]
    )
    assert invoke("-i", TREE, "-I", "name", mode, *queries, *args) == 0
    expected = tree_fixture().mod.prune(
        "a", "c", require_root=require, preserve_dists=preserve, include_stem=True
    )
    assert capsys.readouterr().out == portable_newick(expected)


@pytest.mark.parametrize(
    "selectors", [["a", "c"], ["0", "idx:2"], ["name:a", "~^[ac]$", "a"]]
)
def test_query_forms_deduplicate_and_preserve_order(selectors, capsys):
    assert invoke("-i", TREE, "-I", "name", "-n", *selectors) == 0
    assert toytree.tree(capsys.readouterr().out).get_tip_labels() == ["a", "c"]


def test_duplicate_and_numeric_names(capsys):
    text = "(('0':1,'0':2)X:3,z:4)R;"
    assert invoke("-i", text, "-n", "name:0") == 0
    assert toytree.tree(capsys.readouterr().out).get_tip_labels() == ["0", "0"]
    assert invoke("-i", text, "-n", "0") == 0
    assert toytree.tree(capsys.readouterr().out).nnodes == 1


def test_internal_selection_is_not_implicit_clade(capsys):
    assert invoke("-i", TREE, "-I", "name", "-n", "AB") == 0
    result = toytree.tree(capsys.readouterr().out)
    assert result.nnodes == 1 and result.treenode.name == "AB"
    assert invoke("-i", TREE, "-I", "name", "-c", "AB") == 0
    assert toytree.tree(capsys.readouterr().out).get_tip_labels() == ["a", "b"]


@pytest.mark.parametrize(
    "args",
    [
        [],
        ["-n"],
        ["-d"],
        ["-c"],
        ["-n", "a", "-d", "b"],
        ["-n", "a", "-c", "b"],
        ["-d", "a", "-c", "b"],
    ],
)
def test_missing_empty_and_multiple_modes_fail_before_input(args, monkeypatch, capsys):
    class NoRead:
        def isatty(self):
            raise AssertionError("must not read input")

    monkeypatch.setattr(sys, "stdin", NoRead())
    with pytest.raises(SystemExit) as exc:
        invoke(*args)
    assert exc.value.code == 2
    assert not capsys.readouterr().out


@pytest.mark.parametrize("option", ["-r", "-p"])
def test_clade_rejects_irrelevant_controls_before_input(option, monkeypatch, capsys):
    class NoRead:
        def isatty(self):
            raise AssertionError("must not read input")

    monkeypatch.setattr(sys, "stdin", NoRead())
    assert invoke("-c", "a", option) == 1
    captured = capsys.readouterr()
    assert not captured.out and "--clade cannot" in captured.err


@pytest.mark.parametrize(
    "args",
    [
        ["-n", "missing"],
        ["-c", "~missing"],
        ["-d", "AB"],
        ["-d", "R"],
        ["-d", "~.*"],
        ["-d", "a", "b", "c", "d", "e"],
    ],
)
def test_invalid_queries_preserve_output(args, tmp_path, capsys):
    dest = tmp_path / "existing.nwk"
    dest.write_text("unchanged")
    assert invoke("-i", TREE, "-I", "name", *args, "-o", dest) == 1
    assert not capsys.readouterr().out
    assert dest.read_text() == "unchanged"


@pytest.mark.parametrize("nexus", [False, True])
def test_stdin_file_same_path_and_metadata(nexus, tmp_path, monkeypatch, capsys):
    tree = tree_fixture()
    tree.get_nodes("DE")[0].lost = 5
    tree[0].typed = {"number": 2**70, "vector": (None, -0.0, "001")}
    tree = tree.set_node_data("lost", metadata={"association": "edge"})
    tree = tree.set_node_data("typed", metadata={"notes": {"source": "survey"}})
    text = tree.write(
        features=set(tree.features) - {"idx", "height"},
        include_metadata=True,
        nexus=nexus,
    )
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(text.encode())))
    assert invoke("-i", "-", "-n", "a", "c", "-o", "-") == 0
    captured = capsys.readouterr()
    assert not captured.err
    expected = portable_newick(tree.mod.prune("a", "c"))
    assert captured.out == expected
    dest = tmp_path / "same.nwk"
    dest.write_text(text)
    assert invoke("-i", dest, "-n", "a", "c", "-o", dest) == 0
    assert dest.read_text() == expected
    assert not capsys.readouterr().out


@pytest.mark.parametrize("failure", ["serialize", "publish", "invalid-length"])
def test_failed_publication_has_no_partial_output(
    failure, tmp_path, monkeypatch, capsys
):
    from toytree.cli import _node_data, _tree_transport

    tree = tree_fixture()
    if failure == "serialize":
        tree[0].unsupported = object()
    if failure == "invalid-length":
        tree[0]._dist = float("inf")
    monkeypatch.setattr(_tree_transport, "read_tree_auto", lambda *a, **k: tree)
    if failure == "publish":

        def fail(*a, **k):
            raise OSError("publication failed")

        monkeypatch.setattr(_node_data.os, "replace", fail)
    dest = tmp_path / "same.nwk"
    dest.write_text(TREE)
    assert invoke("-i", dest, "-n", "a", "c", "-o", dest, "--stats") == 1
    captured = capsys.readouterr()
    assert not captured.out and "Tips:" not in captured.err
    assert dest.read_text() == TREE
    assert list(tmp_path.iterdir()) == [dest]


def test_multitree_warning_and_single_tip(capsys):
    assert invoke("-i", "(a,b);(c,d);", "-n", "a") == 0
    captured = capsys.readouterr()
    assert "first" in captured.err.lower()
    assert toytree.tree(captured.out).get_tip_labels() == ["a"]
    assert invoke("-i", "a:5;", "-n", "a", "--include-stem") == 0
    assert toytree.tree(capsys.readouterr().out).treenode.dist == 5


def test_pipeline_draw_and_plain_export(tmp_path, capsys):
    assert invoke("-i", TREE, "-I", "name", "-d", "b", "e") == 0
    text = capsys.readouterr().out
    path = tmp_path / "pruned.svg"
    assert main(shlex.join(["draw", "-i", text, "-o", str(path)])) == 0
    assert "<svg" in path.read_text()
    capsys.readouterr()
    assert main(shlex.join(["io", "-i", text, "-x"])) == 0
    plain = capsys.readouterr().out
    assert "TOYTREE" not in plain
    assert toytree.tree(plain).get_tip_labels() == ["a", "c", "d"]


def test_help_schema_and_prefix(capsys):
    with pytest.raises(SystemExit) as exc:
        main("pr -h")
    assert exc.value.code == 0
    text = capsys.readouterr().out
    for part in [
        "| prune:",
        "Selection (exactly one required)",
        "Root / Lengths:",
        "Examples",
        "--clade str",
        "--include-stem",
        "cli-trees/#prune-or-extract-a-clade",
    ]:
        assert part in text
    with pytest.raises(SystemExit) as exc:
        invoke("--schema")
    assert exc.value.code == 0
    schema = json.loads(capsys.readouterr().out)
    assert schema["command"] == "prune"
    assert {x["destination"] for x in schema["options"]} >= {
        "nodes",
        "drop",
        "clade",
        "include_stem",
        "stats",
    }


def test_every_help_example_executes(tmp_path, monkeypatch):
    from contextlib import redirect_stdout

    from toytree.cli.subparsers import get_parser_prune

    monkeypatch.chdir(tmp_path)
    tree = toytree.tree(
        "(((a:1,b:1)AB:1,c:2)ABC:1,('001':3,d:3,outgroup1:3)OTHER:1)R:2;",
        internal_labels="name",
    )
    (tmp_path / "TREE.nwk").write_text(portable_newick(tree))
    examples = [
        line[2:]
        for line in get_parser_prune().format_help().splitlines()
        if line.startswith("$ ")
    ]
    assert len(examples) == 5
    for example in examples:
        payload = ""
        for stage in example.split(" | "):
            tokens = shlex.split(stage)
            assert tokens[0] == "toytree"
            with io.TextIOWrapper(io.BytesIO(payload.encode())) as source:
                out = io.StringIO()
                with monkeypatch.context() as patch, redirect_stdout(out):
                    patch.setattr(sys, "stdin", source)
                    assert main(shlex.join(tokens[1:])) == 0
                payload = out.getvalue()
    assert toytree.tree(tmp_path / "pruned.nwk").get_tip_labels() == ["a", "c", "d"]
    assert "<svg" in (tmp_path / "clade.svg").read_text()
    assert toytree.tree(tmp_path / "plain.nwk").get_tip_labels() == ["a", "001"]
    assert "TOYTREE" not in (tmp_path / "plain.nwk").read_text()
