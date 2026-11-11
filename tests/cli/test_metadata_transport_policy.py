"""Default CLI preservation, explicit export boundaries, and pipe correctness."""

import math
import shlex
import struct
import subprocess
import sys

import numpy as np
import pytest

import toytree
from toytree.cli._tree_transport import (
    read_tree_auto,
    write_tree_output,
)
from toytree.cli.main import main


def assert_value(actual, expected, normalize=False):
    """Compare native container types and exact floating-point representations."""
    if normalize and isinstance(expected, np.generic):
        expected = expected.item()
    elif normalize and isinstance(expected, np.ndarray):
        expected = expected.tolist()
    assert type(actual) is type(expected)
    if isinstance(expected, float):
        if math.isnan(expected):
            assert math.isnan(actual)
        else:
            assert struct.pack(">d", actual) == struct.pack(">d", expected)
    elif isinstance(expected, (tuple, list)):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            assert_value(a, b, normalize)
    elif isinstance(expected, dict):
        assert list(actual) == list(expected)
        for key in expected:
            assert_value(actual[key], expected[key], normalize)
    else:
        assert actual == expected


def assert_tree(actual, expected, normalize=False):
    """Match ordered structural positions, without relying on unique names."""
    assert actual.nnodes == expected.nnodes
    assert actual.feature_metadata == expected.feature_metadata
    assert actual.edge_features == expected.edge_features
    assert actual.features == expected.features
    for a, b in zip(actual.traverse("preorder"), expected.traverse("preorder")):
        assert len(a.children) == len(b.children)
        for key in set(expected.features) - {"idx", "height"}:
            assert hasattr(a, key) == hasattr(b, key)
            if hasattr(b, key):
                assert_value(getattr(a, key), getattr(b, key), normalize)


@pytest.fixture
def tagged():
    """Build sparse native data with node/edge semantics and named internal nodes."""
    tree = toytree.tree(
        "((a:1,b:2)Inner:1,(c:2,d:3)Other:1)Root:0;", internal_labels="name"
    )
    tree[-2].support = 0.12345678901234566
    tree[-1].root_only = {"large": 2**100 + 1, "tuple": (True, None), "empty": []}
    tree[0].sparse = "001"
    tree[1].sparse = None
    tree[2].nested = {"text": "a,β[|]='", "list": [1, -0.0, None]}
    tree = tree.set_node_data(
        "rate",
        {i: 0.1 + i / 100 for i in range(tree.nnodes)},
        metadata={"association": "edge", "notes": {"units": "per time"}},
    )
    tree = tree.set_node_data(
        "p",
        default=[0.25, 0.75],
        metadata={"state_labels": ["B", "A"], "type": "probabilities"},
    )
    return tree


@pytest.mark.parametrize(
    "operation",
    ["root", "prune", "relabel", "set-node-data", "make-ultrametric", "rtree"],
)
def test_commands_preserve_result(tagged, tmp_path, operation):
    """Compare metadata text pipelines with equivalent public operations."""
    source, dest = tmp_path / "input.tree", tmp_path / "output.tree"
    tagged.write(
        source,
        features=set(tagged.features) - {"idx", "height"},
        include_metadata=True,
    )
    if operation == "root":
        argv = ["root", "outgroup", "-n", "a"]
        expected = tagged.root("a")
    elif operation == "prune":
        argv = ["prune", "-n", "a", "b", "c"]
        expected = tagged.mod.prune("a", "b", "c")
    elif operation == "relabel":
        argv = ["relabel", "--prepend", "sample_"]
        expected = tagged.relabel(fn=lambda name: "sample_" + name)
    elif operation == "set-node-data":
        argv = ["set-node-data", "-f", "new", "-d", "2"]
        expected = tagged.set_node_data("new", default=2)
    elif operation == "make-ultrametric":
        argv = ["make-ultrametric", "--method", "extend"]
        expected = tagged.mod.edges_extend_tips_to_align()
    else:
        argv = [
            "rtree",
            "simulate-branch-rates",
            "--model",
            "strict",
            "--mean-rate",
            "0.01",
            "--prefix",
            "simulated",
        ]
        expected = toytree.rtree.simulate_branch_rates(
            tagged, model="strict", mean_rate=0.01, prefix="simulated"
        )
        assert expected.feature_metadata["rate"] == tagged.feature_metadata["rate"]
        assert [n.rate for n in expected] == [n.rate for n in tagged]
    argv += ["-i", str(source), "-o", str(dest)]
    assert main(shlex.join(argv)) == 0
    assert "metadata_v2=" in dest.read_text()
    assert_tree(read_tree_auto(str(dest)), expected, normalize=True)


def cli(argv, data=None, cwd=None):
    """Run a real process with byte streams to exercise pipe behavior."""
    return subprocess.run(
        [sys.executable, "-m", "toytree.cli.main", *argv],
        input=data,
        capture_output=True,
        cwd=cwd,
    )


def test_io_consumes_stdin_once_and_stdout_dash(tagged, tmp_path):
    """Convert piped metadata text without losing bytes or creating a dash file."""
    data = tagged.write(
        features=set(tagged.features) - {"idx", "height"}, include_metadata=True
    ).encode()
    result = cli(["io", "-o", "-"], data, tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == data.strip()
    output = cli(["io", "--include-metadata", "-o", "-"], result.stdout, tmp_path)
    assert output.returncode == 0, output.stderr
    assert_tree(toytree.tree(output.stdout.decode()), tagged)
    assert not (tmp_path / "-").exists()


def test_io_custom_stdin_and_index():
    """Apply custom input syntax and select the requested record before encoding."""
    source = b"(a:1[&&NHX:x=001],b:2);(c:1[&&NHX:x=2],d:2);"
    result = cli(
        [
            "io",
            "--index",
            "1",
            "--in-feature-prefix",
            "&&NHX:",
            "--in-feature-delim",
            ":",
        ],
        source,
    )
    assert result.returncode == 0, result.stderr
    tree = toytree.tree(result.stdout.decode())
    assert tree.get_tip_labels() == ["c", "d"]
    assert tree[0].x == 2


def test_io_rejects_contradictory_preservation(capsys):
    """Reject preservation and stripping together without output."""
    assert main('io -i "(a,b);" -x --include-metadata') == 1
    captured = capsys.readouterr()
    assert not captured.out and "--exclude-features" in captured.err


@pytest.mark.parametrize(
    "command",
    [
        "rtree unittree -n 3",
        "root midpoint",
        "prune",
        "relabel",
        "set-node-data -f x -d 1",
        "anc-state ctmc -f X -n 2",
        "make-ultrametric --method extend",
        "consensus",
    ],
)
@pytest.mark.parametrize(
    "flag", ["--include-metadata", "--no-include-metadata", "-x", "--exclude-features"]
)
def test_export_flags_belong_only_to_io(command, flag):
    """Keep serialization options out of operation commands."""
    with pytest.raises(SystemExit) as exc:
        main(
            f'{command} -i "(a,b);" {flag}'
            if not command.startswith("rtree")
            else f"{command} {flag}"
        )
    assert exc.value.code == 2


def test_unsupported_value_identifies_feature_and_keeps_destination(tagged, tmp_path):
    """Explain unrepresentable features and leave existing output intact."""
    dest = tmp_path / "keep.nwk"
    dest.write_text("keep")
    tagged[0].opaque = object()
    with pytest.raises(toytree.utils.ToytreeError, match="feature 'opaque'.*portable"):
        write_tree_output(tagged, dest)
    assert dest.read_text() == "keep"


def test_metadata_pipeline_and_explicit_export(tmp_path):
    """Exercise text-first examples through export and a graphic consumer."""
    generated = cli(["rtree", "unittree", "-n", "8", "--seed", "123"])
    assert generated.returncode == 0
    text = generated.stdout
    for args in [
        ["set-node-data", "-f", "group", "-s", "r0=A", "r1=B", "-d", "C"],
        ["root", "midpoint"],
        ["relabel", "--prepend", "sample_"],
    ]:
        result = cli(args, text)
        assert result.returncode == 0, result.stderr
        assert b"metadata_v2=" in result.stdout
        text = result.stdout
    final = toytree.tree(text.decode())
    assert final.get_nodes("sample_r0")[0].group == "A"
    for options, envelope, feature in [
        ([], True, True),
        (["-m"], False, True),
        (["--no-metadata"], False, True),
        (["--no-include-metadata"], False, True),
        (["--include-metadata"], True, True),
        (["-x"], False, False),
    ]:
        result = cli(["io", *options], text)
        assert result.returncode == 0, result.stderr
        assert (b"metadata_v2=" in result.stdout) == envelope
        assert ("group" in toytree.tree(result.stdout.decode()).features) == feature
    drawn = cli(
        ["draw", "-o", str(tmp_path / "tree.svg"), "--tip-labels-colors", "group"], text
    )
    assert drawn.returncode == 0, drawn.stderr
    assert "<svg" in (tmp_path / "tree.svg").read_text()


def test_ancestral_and_consensus_results_preserve_metadata(tagged, tmp_path):
    """Preserve the result of inference without adding implicit aggregation."""
    tagged = tagged.set_node_data(
        "X",
        {"a": "A", "b": "B", "c": "A", "d": "B"},
        metadata={"state_labels": ["A", "B"], "notes": {"source": "observations"}},
    )
    source, dest = tmp_path / "source.nwk", tmp_path / "result.tree"
    tagged.write(
        source, features=set(tagged.features) - {"idx", "height"}, include_metadata=True
    )
    expected = tagged.copy()
    expected.pcm.infer_ancestral_states_discrete_ctmc(
        data="X", nstates=2, model="ER", inplace=True
    )
    for feature in ("X_anc", "X_anc_posterior"):
        expected.set_node_data(
            feature,
            expected.get_node_data(feature),
            metadata={**expected.feature_metadata[feature], "association": "node"},
            inplace=True,
        )
    assert (
        main(
            shlex.join(
                [
                    "anc-state",
                    "ctmc",
                    "-i",
                    str(source),
                    "-f",
                    "X",
                    "-n",
                    "2",
                    "-m",
                    "ER",
                    "-o",
                    str(dest),
                ]
            )
        )
        == 0
    )
    assert_tree(read_tree_auto(str(dest)), expected, normalize=True)
    # Consensus intentionally creates a new tree and maps only requested data.
    # Both basal edges represent one split, so their mapped rate must agree.
    tagged.treenode.children[1].rate = tagged.treenode.children[0].rate
    trees = [tagged, tagged.copy()]
    toytree.mtree(trees).write(source, features=["rate"], include_metadata=True)
    expected = toytree.infer.consensus_tree(trees, min_freq=0.5)
    expected = toytree.infer.consensus_features(expected, trees, edge_features=["rate"])
    # The schema covers exported result features, not unused source declarations.
    assert "rate" not in expected.features
    expected.edge_features.discard("rate")
    assert (
        main(
            shlex.join(
                [
                    "consensus",
                    "-i",
                    str(source),
                    "--edge-features",
                    "rate",
                    "-o",
                    str(dest),
                ]
            )
        )
        == 0
    )
    assert_tree(read_tree_auto(str(dest)), expected, normalize=True)


def test_tree_guide_examples(cli_doc_workflows):
    """Published exports preserve typed data in both Newick and NEXUS."""
    workdir, _ = cli_doc_workflows
    directory = workdir / "cli-trees"
    expected = toytree.tree(directory / "annotated.nwk")
    assert_tree(toytree.tree(directory / "saved.nwk"), expected)
    assert_tree(toytree.tree(directory / "saved.nex"), expected)
    assert "habitat" not in toytree.tree(directory / "plain.nwk").features
    assert "<svg" in (directory / "inspected.svg").read_text()


def test_metadata_export_namespace_is_reusable(tmp_path):
    """Runtime default resolution must not turn implicit options into explicit ones."""
    from toytree.cli.cli_io import run_io
    from toytree.cli.subparsers import get_parser_io

    destination = tmp_path / "tree.nwk"
    args = get_parser_io().parse_args(["-i", "(a,b);", "-o", str(destination)])
    run_io(args)
    first = destination.read_bytes()
    run_io(args)
    assert destination.read_bytes() == first
