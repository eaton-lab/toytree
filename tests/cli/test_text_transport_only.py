"""The CLI exchanges portable tree text and never loads binary tree payloads."""

import io
import json
import shlex
import sys
from unittest.mock import patch

import pytest

import toytree
from toytree.cli.main import main
from toytree.io.src.transport.binary import serialize_tree_binary

PRODUCERS = [
    "io",
    "prune",
    "relabel",
    "set-data -f X -d 1",
    "load-data",
    "set-node-data -f X -d 1",
    "consensus",
    "make-ultrametric",
    "view --pass-through",
    *[f"root {method}" for method in ("outgroup", "midpoint", "mad", "dlc", "unroot")],
    *[
        f"rtree {method}"
        for method in ("unittree", "random-topology", "simulate-branch-rates")
    ],
    *[
        f"anc-state {method}"
        for method in (
            "ctmc",
            "hidden-ctmc",
            "correlated-ctmc",
            "threshold",
            "continuous",
            "continuous-regime",
            "multivariate-continuous",
            "pic",
            "pgls",
        )
    ],
]


@pytest.mark.parametrize("command", PRODUCERS)
@pytest.mark.parametrize("flag", ["-b", "--binary-out"])
def test_removed_binary_flags_are_errors(command, flag, capsys):
    """Removed switches fail during parsing, before reading or publishing data."""
    with pytest.raises(SystemExit) as exc:
        main(f"{command} {flag}")
    assert exc.value.code == 2
    assert not capsys.readouterr().out


@pytest.mark.parametrize("command", PRODUCERS)
def test_help_has_no_binary_option(command, capsys):
    """Every producer's help describes only the supported text transport."""
    with pytest.raises(SystemExit) as exc:
        main(f"{command} --help")
    assert exc.value.code == 0
    help_text = capsys.readouterr().out
    assert "--binary-out" not in help_text
    assert " -b " not in help_text


@pytest.mark.parametrize(
    "command",
    [
        "anc-state ctmc --schema",
        "set-data --schema",
        "load-data --schema",
        "view --schema",
    ],
)
def test_discovery_has_no_binary_option(command, capsys):
    """Machine discovery must not advertise a removed argument."""
    try:
        assert main(command) == 0
    except SystemExit as exc:
        assert exc.code == 0
    text = capsys.readouterr().out
    json.loads(text)
    assert "binary_out" not in text and "binary-out" not in text


@pytest.mark.parametrize(
    "command",
    [
        "io",
        "root midpoint",
        "prune -n a b",
        "relabel --prepend X_",
        "set-data -f X -d 1",
        "get-data",
        "view --pass-through",
        "draw --spec",
        "anc-state ctmc -f X -n 2",
        "make-ultrametric --method extend",
        "rtree simulate-branch-rates --model strict",
    ],
)
@pytest.mark.parametrize("stdin", [False, True])
def test_binary_input_rejected_without_unpickling_or_output(
    command, stdin, tmp_path, capsys
):
    """Reject native objects before reading pickle or replacing any destination."""
    source = tmp_path / "source.nwk"
    dest = tmp_path / "keep.nwk"
    payload = serialize_tree_binary(toytree.tree("((a,b),c);"))
    source.write_bytes(payload)  # Header detection must ignore the filename suffix.
    dest.write_text("keep")
    stream = io.TextIOWrapper(io.BytesIO(payload), encoding="utf-8")
    argv = shlex.split(command) + ["-i", "-" if stdin else str(source), "-o", str(dest)]
    with (
        patch.object(sys, "stdin", stream),
        patch("pickle.loads", side_effect=AssertionError("must not unpickle")),
    ):
        assert main(shlex.join(argv)) == 1
    captured = capsys.readouterr()
    assert not captured.out
    assert "Binary CLI tree transport has been removed" in captured.err
    assert "Traceback" not in captured.err
    assert dest.read_text() == "keep"
