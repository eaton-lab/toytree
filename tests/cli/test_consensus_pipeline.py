"""Consensus pipelines share the public API and publish only complete outputs."""

import io
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.cli._node_data import portable_newick
from toytree.cli.cli_consensus import run_consensus
from toytree.cli.subparsers import get_parser_consensus

TREES = "((a:1,b:1):2,(c:1,d:1):2);\n((a:2,b:2):3,(c:2,d:2):3);"


def run(argv):
    """Run."""
    run_consensus(get_parser_consensus().parse_args(argv))


@pytest.mark.parametrize(
    "extra", [[], ["-F", "dist"], ["-f", "height"], ["-F", "dist", "-c"]]
)
def test_target_mapping_matches_public_api(tmp_path, capsys, extra):
    """Target mapping matches public api."""
    trees = toytree.mtree(TREES)
    target = tmp_path / "target.nwk"
    target.write_text(portable_newick(trees[0]))
    run(["-i", TREES, "-t", str(target), "-o", "-", "--stats", *extra])
    output = capsys.readouterr()
    actual = toytree.tree(output.out)
    args = get_parser_consensus().parse_args(extra)
    expected = trees.get_consensus_features(
        trees[0],
        features=args.features,
        edge_features=args.edge_features,
        conditional=args.conditional,
    )
    assert portable_newick(actual) == portable_newick(expected)
    assert "2 source trees, 4 tips, 1 internal splits (mapped)" in output.err


def test_piped_input_and_same_path_atomic_output(tmp_path, monkeypatch, capsys):
    """Piped input and same path atomic output."""
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(TREES.encode())))
    run(["-m", "1", "-o", "-"])
    expected = portable_newick(
        toytree.infer.consensus_tree(toytree.mtree(TREES), min_freq=1)
    )
    assert capsys.readouterr().out == expected
    path = tmp_path / "trees.nwk"
    path.write_text(TREES)
    run(["-i", str(path), "-o", str(path), "-m", "1"])
    assert path.read_text() == expected


def test_target_on_stdin(tmp_path, monkeypatch, capsys):
    """Target on stdin."""
    sources = tmp_path / "trees.nwk"
    sources.write_text(TREES)
    monkeypatch.setattr(
        sys, "stdin", io.TextIOWrapper(io.BytesIO(TREES.splitlines()[0].encode()))
    )
    run(["-i", str(sources), "-t", "-"])
    assert toytree.tree(capsys.readouterr().out).ntips == 4


@pytest.mark.parametrize(
    "args,match",
    [
        (["-t", "missing.nwk", "-m", "0"], "--min-freq"),
        (["-u"], "--ultrametric requires"),
        (["-c"], "--conditional requires"),
        (["-u", "-t", "missing.nwk", "-c", "-F", "dist"], "--conditional requires"),
        (["-i", "-", "-t", "-"], "both read stdin"),
    ],
)
def test_invalid_combinations_before_input(args, match, capsys):
    """Invalid combinations before input."""
    with pytest.raises(ValueError, match=match):
        run(["-i", "missing.nwk", *args])
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("value", ["nan", "inf", "-0.1", "1.1", "invalid"])
def test_frequency_rejected_before_input(value, capsys):
    """Frequency rejected before input."""
    with pytest.raises(SystemExit):
        run(["-i", "missing.nwk", "-m", value])
    output = capsys.readouterr()
    assert "[0, 1]" in output.err
    assert output.out == ""


def test_conditional_requires_resolved_edge_feature(capsys):
    """Conditional requires resolved edge feature."""
    with pytest.raises(ValueError, match="at least one edge"):
        run(["-i", TREES, "-f", "height", "-c"])
    assert capsys.readouterr().out == ""


def test_custom_edge_feature_automatic_routing(capsys):
    """Custom edge feature automatic routing."""
    trees = [
        t.set_node_data("rate", default=0.2, edge=True) for t in toytree.mtree(TREES)
    ]
    text = "".join(portable_newick(t) for t in trees)
    run(["-i", text, "-f", "rate", "-c"])
    out = toytree.tree(capsys.readouterr().out)
    assert out[0].rate_mean == 0.2
    assert out.feature_metadata["rate_mean"]["association"] == "edge"
    assert "rate" not in out.feature_metadata


def test_rooted_target_with_height_summaries(capsys):
    """Rooted target with height summaries."""
    run(["-i", TREES, "-t", TREES.splitlines()[0], "-u"])
    out = toytree.tree(capsys.readouterr().out)
    assert out.is_rooted()
    assert out[-1].height == 3
    assert out[-1].height_mean == 4
    assert out[-1].height_count == 2


def test_nexus_translation_and_long_inline(capsys):
    """Nexus translation and long inline."""
    nexus = """#NEXUS
begin trees;
translate 1 alpha, 2 beta, 3 gamma, 4 delta;
tree t1 = ((1:1,2:1):2,(3:1,4:1):2);
tree t2 = ((1:1,2:1):2,(3:1,4:1):2);
end;
"""
    run(["-i", nexus])
    assert set(toytree.tree(capsys.readouterr().out).get_tip_labels()) == {
        "alpha",
        "beta",
        "gamma",
        "delta",
    }
    run(["-i", TREES * 50])
    assert toytree.tree(capsys.readouterr().out).ntips == 4


def test_internal_label_parsing(capsys):
    """Internal label parsing."""
    source = "((a:1,b:1)5:2,(c:1,d:1)5:2);"
    run(["-i", source, "-I", "score", "-f", "score"])
    out = toytree.tree(capsys.readouterr().out)
    # The public parser preserves custom internal labels as strings, not numbers.
    assert (
        toytree.tree(source, internal_labels="score").get_mrca_node("a", "b").score
        == "5"
    )
    assert out.get_mrca_node("a", "b").score_count == 0
    assert np.isnan(out.get_mrca_node("a", "b").score_mean)


@pytest.mark.parametrize("failure", ["serialization", "replace", "metadata", "tips"])
def test_failures_leave_destination_and_stdout_unchanged(
    tmp_path, monkeypatch, capsys, failure
):
    """Failures leave destination and stdout unchanged."""
    destination = tmp_path / "output.nwk"
    destination.write_text("original")
    argv = ["-i", TREES, "-o", str(destination)]
    if failure == "serialization":

        def fail(tree):
            raise ValueError("cannot serialize")

        monkeypatch.setattr("toytree.cli._node_data.portable_newick", fail)
    elif failure == "replace":

        def fail(*args):
            raise OSError("cannot publish")

        monkeypatch.setattr(os, "replace", fail)
    elif failure == "metadata":
        tree = toytree.tree(TREES.splitlines()[0]).set_node_data(
            "category", default=1, metadata={"type": "categorical", "state_labels": [1]}
        )
        argv = ["-i", portable_newick(tree), "-f", "category", "-o", str(destination)]
    else:
        argv[1] += "\n(x:1,y:1);"
    with pytest.raises((ValueError, OSError)):
        run(argv)
    assert destination.read_text() == "original"
    assert capsys.readouterr().out == ""
    assert list(tmp_path.iterdir()) == [destination]


@pytest.mark.parametrize("option", ["--help", "--schema"])
def test_discovery_is_lazy(option):
    """Discovery is lazy."""
    code = f"""
import sys
from toytree.cli.subparsers import get_parser_consensus
try:
    get_parser_consensus().parse_args([{option!r}])
except SystemExit as exc:
    assert exc.code == 0
assert 'toytree.infer.src.trees.consensus' not in sys.modules
assert 'numpy' not in sys.modules
assert 'toyplot' not in sys.modules
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    if option == "--help":
        assert "| consensus:" in result.stdout
        assert "Feature mapping:" in result.stdout
        assert "Examples\n--------" in result.stdout
        assert "-t, --target path" in result.stdout
        assert "INPUT" not in result.stdout
    else:
        schema = json.loads(result.stdout)
        assert "--target" in str(schema)
        assert "--stats" in str(schema)


def test_consensus_prefix_and_ambiguity():
    """Consensus prefix and ambiguity."""
    from toytree.cli.main import _expand_subcommand_prefix, setup_parsers

    parser = setup_parsers()
    assert parser.parse_args(
        _expand_subcommand_prefix(parser, ["cons", "-i", TREES])
    )._handler.endswith(":run_consensus")
    with pytest.raises(SystemExit):
        _expand_subcommand_prefix(parser, ["c"])


def test_all_help_examples_run(tmp_path):
    """Execute actual help pipelines with typed fixtures and inspect their outputs."""
    for filename in ["trees.nwk", "posterior.nwk"]:
        (tmp_path / filename).write_text(TREES)
    for filename in ["reference.nwk", "rooted.nwk"]:
        (tmp_path / filename).write_text(TREES.splitlines()[0])
    rates = [
        t.set_node_data("rate", default=0.25, edge=True) for t in toytree.mtree(TREES)
    ]
    (tmp_path / "rates.nwk").write_text("".join(portable_newick(t) for t in rates))
    examples = [
        line[2:]
        for line in get_parser_consensus().format_help().splitlines()
        if line.startswith("$ ")
    ]
    assert len(examples) == 6
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
    )
    for example in examples:
        result = subprocess.run(
            ["bash", "-o", "pipefail", "-c", example],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, (example, result.stderr)
        assert result.stdout == ""
    assert "<svg" in (tmp_path / "consensus.svg").read_text()
    assert "TOYTREE" not in (tmp_path / "strict.nwk").read_text()
    assert (
        toytree.tree(tmp_path / "supported.nwk").get_topology_id()
        == toytree.tree(tmp_path / "reference.nwk").get_topology_id()
    )
    assert toytree.tree(tmp_path / "rates-summary.nwk")[0].rate_mean == 0.25
    assert toytree.tree(tmp_path / "summarized.nwk")[-1].height_mean == 4
