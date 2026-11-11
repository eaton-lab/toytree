"""Current data commands and lossless compatibility adapters."""

import io
import json
import subprocess
import sys
from contextlib import redirect_stdout

import pytest

import toytree
from toytree.cli import main
from toytree.cli._node_data import portable_newick
from toytree.cli._node_data_cli import get_data_parser
from toytree.cli.cli_get_node_data import run_get_node_data
from toytree.cli.cli_set_node_data import run_set_node_data
from toytree.utils import ToytreeError


def run(command, *args):
    """Run."""
    namespace = get_data_parser(command=command).parse_args(list(map(str, args)))
    out = io.StringIO()
    with redirect_stdout(out):
        (run_get_node_data if command.startswith("get-") else run_set_node_data)(
            namespace
        )
    return out.getvalue()


@pytest.fixture
def treefile(tmp_path):
    """Treefile."""
    path = tmp_path / "tree.nwk"
    path.write_text("((a:1,b:1):1,c:2);")
    return path


def test_setter_commands_share_dtype_and_type_flags(treefile):
    """Both setter entrypoints distinguish parsing dtype from interpretation type."""
    output = run(
        "set-data",
        "-i",
        treefile,
        "-f",
        "X",
        "--set",
        "a=001",
        "b=2",
        "--dtype",
        "str",
        "--type",
        "categorical",
    )
    tree = toytree.tree(output)
    assert tree[0].X == "001"
    assert tree.feature_metadata["X"]["state_labels"] == ("001", "2")
    old = run(
        "set-node-data",
        "-i",
        treefile,
        "-f",
        "X",
        "--set",
        "a=001",
        "b=2",
        "--dtype",
        "str",
        "--type",
        "categorical",
    )
    assert old == output
    with pytest.raises(SystemExit):
        get_data_parser(command="set-data").parse_args(["--type", "str"])


@pytest.mark.parametrize("command", ["set-data", "set-node-data", "load-data"])
@pytest.mark.parametrize("flag", ["--value-kind", "--state-label-type", "--table-type"])
def test_removed_type_spellings_are_rejected(command, flag):
    """No command keeps the obsolete representation or interpretation spellings."""
    with pytest.raises(SystemExit) as error:
        get_data_parser(command=command).parse_args(
            (["--table", "traits.tsv"] if command == "load-data" else [])
            + [flag, "str"]
        )
    assert error.value.code == 2


@pytest.mark.parametrize("command", ["set-data", "set-node-data", "load-data"])
def test_dtype_and_type_schema_destinations(command, capsys):
    """Discovery exposes the same names that runtime handlers consume."""
    with pytest.raises(SystemExit) as error:
        get_data_parser(command=command).parse_args(["--schema"])
    assert error.value.code == 0
    fields = {
        flag: field for field in json.loads(capsys.readouterr().out)["options"]
        for flag in field["flags"]
    }
    if command != "load-data":
        assert fields["--dtype"]["destination"] == "dtype"
        assert fields["--type"]["destination"] == "type"
        assert fields["--state-label-dtype"]["destination"] == "state_label_dtype"
        assert fields["--type"]["choices"] == ["categorical", "probabilities"]
        namespace = get_data_parser(command=command).parse_args([
            "--dtype", "str", "--type", "categorical",
            "--state-labels", "2", "0", "--state-label-dtype", "int",
        ])
        assert namespace.dtype == "str" and namespace.type == "categorical"
        assert namespace.state_label_dtype == "int"
    if command != "set-data":
        assert fields["--column-dtype"]["destination"] == "column_dtypes"


@pytest.mark.parametrize("command", ["get-data", "get-node-data"])
def test_metadata_headings_match_python_vocabulary(command, treefile, tmp_path):
    """CLI inspection distinguishes representation from scientific interpretation."""
    annotated = tmp_path / "annotated.nwk"
    annotated.write_text(run(
        "set-data", "-i", treefile, "-f", "X", "--dtype", "str",
        "--type", "categorical", "-s", "a=001", "b=2",
    ))
    text = run(command, "-i", annotated, "-f", "X", "--metadata")
    assert text.splitlines()[0].split() == [
        "association", "dtype", "type", "state_labels", "present",
        "missing", "absent", "notes",
    ]
    assert "categorical" in text and "str" in text


def test_load_then_declare_then_inspect(treefile, tmp_path):
    """Load then declare then inspect."""
    table = tmp_path / "traits.tsv"
    table.write_text("name\thabitat\na\tforest\nb\tgrassland\n")
    output = run("load-data", "-i", treefile, "--table", table)
    assert output == run("set-node-data", "-i", treefile, "--table", table)
    annotated = tmp_path / "annotated.nwk"
    annotated.write_text(output)
    annotated.write_text(
        run("set-data", "-i", annotated, "-f", "habitat", "--type", "categorical")
    )
    tree = toytree.tree(annotated)
    assert tree.feature_metadata["habitat"]["state_labels"] == ("forest", "grassland")
    assert run("get-data", "-i", annotated, "--metadata") == run(
        "get-node-data", "-i", annotated, "--metadata"
    )
    saved = tmp_path / "data.json"
    saved.write_text(run("get-data", "-i", annotated, "--json"))
    assert run("load-data", "-i", treefile, "--from-json", saved) == portable_newick(
        tree
    )


def test_documented_tsv_dtypes_and_interpretations(treefile, tmp_path, monkeypatch):
    """The help's actual pipeline agrees with the executable Python example."""
    import doctest
    import importlib
    import shlex

    module = importlib.import_module("toytree.data._src.load_data")
    runner = doctest.DocTestRunner()
    for example in doctest.DocTestFinder().find(module):
        runner.run(example)
    assert runner.summarize().failed == 0
    assert runner.tries > 0

    table = tmp_path / "traits.tsv"
    table.write_text(
        "name\tmass\tsample_id\thabitat\thabitat_probs\n"
        "a\t1.5\t001\tforest\t[0.9, 0.1]\n"
        "b\t2.0\t002\tgrassland\t[0.2, 0.8]\n"
    )
    example = get_data_parser(command="load-data").epilog
    pipeline = example.split("$ ", 1)[1].split("\n$ ", 1)[0]
    pipeline = pipeline.replace("\\\n", "").split(" > ")[0]
    output = ""
    for command in pipeline.split(" | "):
        tokens = shlex.split(command.replace("TREE.nwk", str(treefile)).replace("traits.tsv", str(table)))
        monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(output.encode())))
        output = run(tokens[1], *tokens[2:])
    actual = toytree.tree(output)
    expected = toytree.tree(treefile).load_data(table, column_dtypes={
        "mass": "float", "sample_id": "str", "habitat": "str", "habitat_probs": "json",
    })
    for feature, kind in [("habitat", "categorical"), ("habitat_probs", "probabilities")]:
        expected = expected.set_node_data(feature, metadata={
            "type": kind, "state_labels": ("forest", "grassland"),
        }, metadata_mode="update")
    assert actual.feature_metadata == expected.feature_metadata
    for idx in (0, 1):
        assert type(actual[idx].mass) is float
        assert type(actual[idx].sample_id) is str
        for feature in ("mass", "sample_id", "habitat", "habitat_probs"):
            assert getattr(actual[idx], feature) == getattr(expected[idx], feature)
    assert actual[0].sample_id == "001"


def test_load_options_and_atomic_failure(treefile, tmp_path):
    """Load options and atomic failure."""
    table = tmp_path / "traits.csv"
    table.write_text("query,code,count\na,001,1\nb,NA,2\n")
    result = toytree.tree(
        run(
            "load-data",
            "-i",
            treefile,
            "--table",
            table,
            "--separator",
            ",",
            "--column-dtype",
            "count=str",
        )
    )
    assert result[0].code == "001" and result[0].count == "1"
    destination = tmp_path / "existing.nwk"
    destination.write_text("keep me")
    with pytest.raises(ToytreeError):
        run(
            "load-data",
            "-i",
            treefile,
            "--table",
            table,
            "--separator",
            ",",
            "--column-dtype",
            "code=int",
            "-o",
            destination,
        )
    assert destination.read_text() == "keep me"
    with pytest.raises(ToytreeError):
        run("load-data", "-i", treefile, "--from-json", table, "--replace")


@pytest.mark.parametrize(
    "command", ["set-data", "load-data", "get-data", "set-node-data", "get-node-data"]
)
def test_help_schema_lazy(command):
    """Help schema lazy."""
    script = f"""
import sys
from toytree.cli.main import main
try:
    main({command!r} + " --schema")
except SystemExit as exc:
    assert exc.code == 0
heavy = ("pandas", "numpy", "toyplot", "scipy")
assert not any(k.startswith(heavy) for k in sys.modules)
"""
    proc = subprocess.run(
        [sys.executable, "-c", script], text=True, capture_output=True
    )
    assert proc.returncode == 0, proc.stderr
    schema = json.loads(proc.stdout)
    assert schema["command"].endswith(command)
    help_text = get_data_parser(command=command).format_help()
    assert "Input / Output:" in help_text and "Examples\n--------" in help_text
    if command == "set-data":
        options = help_text.split("Examples")[0]
        assert "--table" not in options and "--from-json" not in options
    if command == "load-data":
        options = help_text.split("Examples")[0]
        assert "--state-labels" not in options and "--set " not in options


def test_current_commands_and_prefixes(capsys):
    """Current commands and prefixes."""
    for abbreviation, canonical in [
        ("set", "set-data"),
        ("get", "get-data"),
        ("load", "load-data"),
        ("io", "io"),
    ]:
        with pytest.raises(SystemExit) as exc:
            main.main(abbreviation + " -h")
        assert exc.value.code == 0
        assert f"usage: {canonical}" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main.main("-h")
    help_text = capsys.readouterr().out
    assert "set-data" in help_text and "load-data" in help_text
    assert "set-node-data" not in help_text and "get-node-data" not in help_text


def test_public_loader_without_cli_imports():
    """Public loader without cli imports."""
    script = """
import io, sys, toytree
tree = toytree.tree("(a,b);")
assert tree.load_data(io.StringIO("name\\tX\\na\\t1\\n"), format="table")[0].X == 1
assert not any(k.startswith("toytree.cli") for k in sys.modules)
"""
    proc = subprocess.run(
        [sys.executable, "-c", script], text=True, capture_output=True
    )
    assert proc.returncode == 0, proc.stderr


def test_new_commands_stdin_and_validate_only(treefile, monkeypatch, capsys):
    """New commands stdin and validate only."""
    monkeypatch.setattr(sys, "stdin", io.StringIO("name\tX\na\t1\n"))
    assert run("load-data", "-i", treefile, "--table", "-", "--validate-only") == ""
    assert "Validated" in capsys.readouterr().err
    with pytest.raises(ToytreeError, match="both read stdin"):
        run("load-data", "-i", "-", "--table", "-")
    with pytest.raises(SystemExit):
        get_data_parser(command="load-data").parse_args([])
