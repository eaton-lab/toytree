"""Discovery, preflight, feature contracts, and publication for simulations."""

import contextlib
import io
import json
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import pytest

import toytree
from toytree.cli._rtree_cli import FUNCTIONS, get_parser_rtree
from toytree.cli.cli_rtree import run_rtree
from toytree.cli.main import main


def run(options):
    """Run."""
    args = get_parser_rtree().parse_args(shlex.split(options))
    stream = io.StringIO()
    with contextlib.redirect_stdout(stream):
        run_rtree(args)
    return stream.getvalue()


@pytest.mark.parametrize("method", FUNCTIONS)
def test_schema_is_lazy_and_bypasses_required_arguments(method):
    """Schema is lazy and bypasses required arguments."""
    script = """import sys
from toytree.cli.main import main
try:
    main(%r)
except SystemExit as exc:
    assert exc.code == 0
assert not set(('numpy', 'pandas', 'scipy', 'toyplot')) & set(sys.modules)
""" % (f"rtree {method} --schema",)
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=True
    )
    data = json.loads(result.stdout)
    assert data["data_format"]["method"] == method
    assert data["data_format"]["function"] == FUNCTIONS[method]
    assert data["data_format"]["units"]
    assert data["data_format"]["restrictions"]
    assert "--randomize-labels" not in [
        f for option in data["options"] for f in option["flags"]
    ]


def test_list_discovery_and_invalid_combinations(capsys):
    """List discovery and invalid combinations."""
    assert main("rtree --list --json") == 0
    data = json.loads(capsys.readouterr().out)
    assert [r["method"] for r in data["methods"]] == list(FUNCTIONS)
    assert main("rtree --list") == 0
    text = capsys.readouterr().out
    assert all(method in text for method in FUNCTIONS)
    assert main("rtree --json") == 1
    assert "requires --list" in capsys.readouterr().err
    assert main("rtree --list unittree -n 4") == 1
    assert "overview options" in capsys.readouterr().err


@pytest.mark.parametrize(
    "options",
    [
        "--model strict --sigma 1",
        "--model strict --category-rates 1",
        "--model discrete",
        "--model discrete --category-rates 1 --mean-rate 2",
        "--model discrete --category-rates 1 2 --category-weights 0.1 0.1",
        "--model uncorrelated-lognormal",
        "--model strict --mean-rate nan",
        "--model strict --mean-rate 0",
        "--model strict --prefix _private",
        "--model strict --seed -1",
    ],
)
def test_invalid_model_options_precede_input(options, monkeypatch, capsys):
    """Invalid model options precede input."""
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **kw: pytest.fail("input read"),
    )
    assert main("rtree simulate-branch-rates " + options) == 1
    result = capsys.readouterr()
    assert not result.out
    assert result.err.startswith("Error:")


@pytest.mark.parametrize("destination", ["directory", "missing-parent"])
def test_destination_precedes_sampling(destination, tmp_path, monkeypatch):
    """Destination precedes sampling."""
    output = (
        tmp_path if destination == "directory" else tmp_path / "absent" / "tree.nwk"
    )
    monkeypatch.setattr(
        toytree.rtree, "unittree", lambda **kw: pytest.fail("simulated")
    )
    with pytest.raises(Exception, match="output destination"):
        run(f"unittree -n 4 -o {output}")


def test_namespaces_metadata_and_same_path(tmp_path):
    """Namespaces metadata and same path."""
    path = tmp_path / "tree.nwk"
    path.write_text("((a:1,b:1):1,c:2);")
    original = path.read_bytes()
    path.chmod(0o640)
    run(
        f"simulate-branch-rates -i {path} --model discrete "
        f"--category-rates .1 1 --seed 3 -o {path}"
    )
    tree = toytree.tree(path)
    assert tree.feature_metadata["rate_category"]["state_labels"] == (0, 1)
    first = path.read_bytes()
    with pytest.raises(Exception, match="collisions"):
        run(f"simulate-branch-rates -i {path} --model strict -o {path}")
    assert path.read_bytes() == first != original
    run(f"simulate-branch-rates -i {path} --model strict -p trial -o {path}")
    assert "trial_rate" in toytree.tree(path).edge_features
    run(
        f"simulate-branch-rates -i {path} --model strict --overwrite-features -o {path}"
    )
    tree = toytree.tree(path)
    assert "rate_category" not in tree.features
    assert "trial_rate" in tree.features
    assert path.stat().st_mode & 0o777 == 0o640


@pytest.mark.parametrize("failure", ["serialize", "replace"])
def test_failed_publication_has_no_success_stats(
    failure, tmp_path, monkeypatch, capsys
):
    """Failed publication has no success stats."""
    target = tmp_path / "result.nwk"
    target.write_text("keep")

    def fail(*a, **kw):
        raise OSError("injected failure")

    if failure == "serialize":
        monkeypatch.setattr("toytree.io.src.trees.writer.write", fail)
    else:
        monkeypatch.setattr("toytree.cli._publication.os.replace", fail)
    assert main(f"rtree bd-process --stop-ntips 4 --seed 3 --stats -o {target}") == 1
    captured = capsys.readouterr()
    assert not captured.out and "births=" not in captured.err
    assert target.read_text() == "keep"
    assert list(tmp_path.iterdir()) == [target]


def test_overflow_rejected_without_output(tmp_path, capsys):
    """Overflow rejected without output."""
    target = tmp_path / "result.nwk"
    target.write_text("keep")
    assert (
        main(
            f"rtree simulate-branch-rates -i '(a:2,b:2);' --model strict "
            f"--mean-rate 1e308 -o {target}"
        )
        == 1
    )
    output = capsys.readouterr()
    assert not output.out
    assert "RuntimeWarning" not in output.err
    assert target.read_text() == "keep"


def test_nexus_stdin_inspection_and_drawing(tmp_path):
    """Nexus stdin inspection and drawing."""
    data = toytree.tree("((a:1,b:1):1,c:2);").write(nexus=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    env["PYTHONPATH"] = str(Path.cwd())
    script = """toytree rtree simulate-branch-rates --model discrete \\
        --category-rates .1 1 --seed 4 -o - > rates.nwk
    toytree get-data -i rates.nwk --metadata -f rate_category
    toytree draw -i rates.nwk --edge-colors rate --edge-colormap Blues -o rates.svg
    toytree io -i rates.nwk -x -o plain.nwk"""
    result = subprocess.run(
        ["bash", "-euo", "pipefail", "-c", script],
        input=data,
        capture_output=True,
        text=True,
        cwd=tmp_path,
        env=env,
        check=True,
    )
    assert "categorical" in result.stdout and "edge" in result.stdout
    assert (tmp_path / "rates.svg").stat().st_size > 0
    assert "TOYTREE" not in (tmp_path / "plain.nwk").read_text()


def test_all_help_examples_execute(tmp_path):
    """All help examples execute."""
    parser = get_parser_rtree()
    methods = next(a for a in parser._actions if a.dest == "method").choices
    (tmp_path / "TIME.nwk").write_text("((a:1,b:1):1,c:2);")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    env["PYTHONPATH"] = str(Path.cwd())
    count = 0
    for name in FUNCTIONS:
        examples = re.findall(
            r"^\$ (.+)$", methods[name].format_help().replace("\\\n", ""), re.M
        )
        assert examples
        for example in examples:
            result = subprocess.run(
                ["bash", "-euo", "pipefail", "-c", example],
                cwd=tmp_path,
                env=env,
                capture_output=True,
                text=True,
                timeout=30,
            )
            assert result.returncode == 0, (example, result.stderr)
            count += 1
    assert count >= 12


def test_list_is_lazy():
    """The registry listing must not load simulation or plotting libraries."""
    script = """import sys
from toytree.cli.main import main
assert main("rtree --list --json") == 0
assert not set(("numpy", "pandas", "scipy", "toyplot")) & set(sys.modules)
"""
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=True
    )
    assert len(json.loads(result.stdout)["methods"]) == 8
