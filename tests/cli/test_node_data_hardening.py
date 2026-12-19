"""Early instruction validation and stable presentation for the data commands."""

import io
import json
import stat

import pytest
from test_data_commands import run

import toytree
from toytree.cli._node_data import portable_newick
from toytree.cli._node_data_cli import get_data_parser
from toytree.cli.cli_get_node_data import run_get_node_data
from toytree.cli.cli_set_node_data import run_set_node_data
from toytree.cli.main import setup_parsers
from toytree.utils import ToytreeError


@pytest.mark.parametrize("command", ["set-data", "set-node-data"])
@pytest.mark.parametrize(
    "options,error",
    [
        (["--set", "broken"], "query=value"),
        (["--set", "a=1", "a=2"], "Duplicate node query"),
        (["--set", "idx:oops=1"], "index selector"),
        (["--set", "~[=1"], "regex selector"),
        (["--set", "a=bad", "--dtype", "int"], "integer"),
        (["--default", "not-json", "--dtype", "json"], "Expecting value"),
        (["--edge", "--association", "node"], "conflicts"),
        (["--state-label-dtype", "int"], "requires --state-labels"),
        (["--state-labels", "01", "1", "--state-label-dtype", "int"], "unique"),
        (["--note", "bad"], "note assignment"),
        (["--note", "x=1", "--note", "x=2"], "note assignment"),
        (["--clear-metadata", "--remove-note", "x"], "cannot be combined"),
        (["--remove-note", "x", "--remove-note", "x"], "distinct"),
        (["--inherit", "--note", "x=1"], "requires --set"),
        (["--dtype", "auto", "--note", "x=1"], "requires --set or --default"),
        ([], "provide assignments"),
    ],
)
def test_set_validation_precedes_input(command, options, error, monkeypatch, capsys):
    """Malformed edits never consume a tree, table, or pipeline."""

    def unread(*args, **kwargs):
        pytest.fail("input must not be read")

    monkeypatch.setattr("toytree.cli._tree_transport.read_tree_auto", unread)
    monkeypatch.setattr("toytree.data._src.interchange.read_text", unread)
    args = get_data_parser(command=command).parse_args(["-f", "X", *options])
    with pytest.raises((ValueError, ToytreeError), match=error):
        run_set_node_data(args)
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("command", ["load-data", "set-node-data"])
@pytest.mark.parametrize(
    "options,error",
    [
        (["--column-dtype", "X=oops"], "column-dtype"),
        (["--column-dtype", "X=int", "--column-dtype", "X=str"], "column-dtype"),
        (["--column-dtype", "X"], "column-dtype"),
        (["--separator", "::"], "separator"),
        (["--query-column", "-1"], "query column"),
        (["--headers", "X", "X"], "unique"),
    ],
)
def test_table_validation_precedes_both_inputs(command, options, error, monkeypatch):
    """Canonical and retained table entrypoints share pre-read validation."""
    aliases = {
        "--separator": "--table-sep",
        "--query-column": "--table-query-column",
        "--headers": "--table-headers",
    }
    if command == "set-node-data":
        options = [aliases.get(token, token) for token in options]
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **k: pytest.fail("tree read"),
    )
    monkeypatch.setattr(
        "toytree.data._src.interchange.read_text",
        lambda *a, **k: pytest.fail("table read"),
    )
    args = get_data_parser(command=command).parse_args(
        ["--table", "missing.tsv", *options]
    )
    with pytest.raises(ToytreeError, match=error):
        run_set_node_data(args)


@pytest.mark.parametrize(
    "command,separator",
    [("load-data", "--separator"), ("set-node-data", "--table-sep")],
)
def test_explicit_default_separator_rejected_with_json(command, separator):
    """A default-valued table flag still expresses an incompatible instruction."""
    args = get_data_parser(command=command).parse_args(
        ["--from-json", "missing.json", separator, "\t"]
    )
    with pytest.raises(ToytreeError, match="--from-json cannot be combined"):
        run_set_node_data(args)


@pytest.mark.parametrize(
    "command,flag",
    [
        ("get-data", "-n"),
        ("get-node-data", "-n"),
        ("get-data", "-f"),
        ("get-node-data", "-f"),
        ("set-data", "--set"),
        ("set-node-data", "--set"),
    ],
)
def test_explicit_empty_flags_are_usage_errors(command, flag):
    """An omitted selection and an explicitly empty selection are distinct."""
    with pytest.raises(SystemExit) as exc:
        get_data_parser(command=command).parse_args([flag])
    assert exc.value.code == 2


@pytest.mark.parametrize("command", ["get-data", "get-node-data"])
@pytest.mark.parametrize(
    "options,error",
    [
        (["-F", "%q"], "floating conversion"),
        (["-F", "%d"], "floating conversion"),
        (["-F", ""], "floating conversion"),
        (["-s", "::"], "one character"),
        (["-n", "idx:oops"], "index selector"),
        (["-n", "~["], "regex selector"),
        (["-f", "name", "name"], "duplicates"),
        (["--long", "--json"], "cannot be combined"),
    ],
)
def test_get_validation_precedes_input(command, options, error, monkeypatch):
    """Formatting validation does not depend on the selected value types."""
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **k: pytest.fail("tree read"),
    )
    args = get_data_parser(command=command).parse_args(options)
    with pytest.raises((ValueError, ToytreeError), match=error):
        run_get_node_data(args)


@pytest.fixture
def source(tmp_path):
    """Provide sparse typed values and explicitly ordered probabilities."""
    tree = toytree.tree("((a:1,b:1):1,c:2);")
    tree[0].large = 2**63 + 1
    tree[1].large = None
    tree[0].number = -0.0
    tree[1].number = float("inf")
    tree[2].number = float("nan")
    tree[0].container = [1.23456, None]
    tree = tree.set_node_data(
        "prob",
        {0: [0.25, 0.75]},
        metadata={"type": "probabilities", "state_labels": ["B", "A"]},
    )
    path = tmp_path / "tree.nwk"
    path.write_text(portable_newick(tree))
    return path


def test_presentation_preserves_large_integers_and_container_values(source):
    """Display transforms cannot coerce sparse integers through floating point."""
    text = run(
        "get-data", "-i", source, "-f", "large", "number", "container", "-F", "%.2f"
    )
    assert str(2**63 + 1) in text
    assert "-0.00" in text and "inf" in text and "nan" in text
    assert "[1.23456, None]" in text
    text = run("get-data", "-i", source, "-f", "large", "-m", "missing")
    assert str(2**63 + 1) in text and "missing" in text


def test_json_ignores_all_presentation_options(source):
    """JSON retains exact values even with invalid but inactive text formats."""
    expected = json.loads(run("get-data", "-i", source, "--json"))
    actual = json.loads(
        run(
            "get-data",
            "-i",
            source,
            "--json",
            "-F",
            "%q",
            "-s",
            "::",
            "-m",
            "NA",
            "-H",
            "-N",
        )
    )
    assert actual == expected
    assert run("get-data", "-i", source, "-f", "name", "-H", "-s", "::")
    assert run("get-data", "-i", source, "--metadata", "-s", "::")


def test_empty_intersections_keep_headers_json_and_metadata(source):
    """A matched internal-node selection intersected with tips is a valid result."""
    options = ["-i", source, "-n", "idx:-1", "--tips-only"]
    text = run("get-data", *options, "-f", "name", "large")
    assert text == "\tname\tlarge\n"
    record = json.loads(run("get-data", *options, "--json"))
    assert record["nodes"] == []
    assert (
        run("get-data", *options, "--long", "-f", "prob")
        == "idx\tname\tfeature\tstate\tprobability\n"
    )
    text = run("get-data", *options, "--metadata", "-f", "prob")
    assert "('B', 'A')" in text and "probabilities" in text
    tree = toytree.tree(source)
    rows = tree.get_node_data("prob", nodes=[], view="metadata")
    assert rows.loc["prob", ["present", "missing", "absent"]].tolist() == [0, 0, 0]
    assert tree.get_node_data([], nodes=[]).shape == (0, 0)


@pytest.mark.parametrize(
    "command,options",
    [
        ("set-data", ["-f", "X", "--default", "1"]),
        ("get-data", []),
        ("load-data", ["--table", "missing.tsv"]),
    ],
)
def test_invalid_destinations_precede_input(command, options, tmp_path, monkeypatch):
    """Known output-path errors do not consume a pipe or load a table."""
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto",
        lambda *a, **k: pytest.fail("tree read"),
    )
    args = get_data_parser(command=command).parse_args(
        [*options, "-o", str(tmp_path / "absent" / "file")]
    )
    with pytest.raises(ValueError, match="directory does not exist"):
        (run_get_node_data if command == "get-data" else run_set_node_data)(args)


@pytest.mark.parametrize(
    "command,options",
    [
        ("set-data", ["-f", "X", "--default", "1"]),
        ("get-data", ["--json"]),
        ("load-data", ["--table", "TABLE"]),
    ],
)
def test_permissions_same_path_and_atomic_failure(
    command, options, source, tmp_path, monkeypatch, capsys
):
    """All three commands retain modes and leave destinations intact on failure."""
    table = tmp_path / "traits.tsv"
    table.write_text("name\tX\na\t1\n")
    options = [str(table) if token == "TABLE" else token for token in options]
    before = source.read_bytes()
    source.chmod(0o640)
    run(command, "-i", source, *options, "-o", source)
    assert stat.S_IMODE(source.stat().st_mode) == 0o640
    source.write_bytes(before)

    def fail(*args):
        raise OSError("replace failed")

    monkeypatch.setattr("toytree.cli._publication.os.replace", fail)
    with pytest.raises(OSError, match="replace failed"):
        run(command, "-i", source, *options, "-o", source)
    assert source.read_bytes() == before
    assert sorted(p.name for p in tmp_path.iterdir()) == ["traits.tsv", "tree.nwk"]
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize(
    "options",
    [
        {"separator": "::"},
        {"column_dtypes": ["X=bad"]},
        {"headers": ["X", "X"]},
        {"query_column": -1},
    ],
)
def test_python_loader_validates_options_before_reading(options):
    """Python table loading uses the same pre-read instruction checks."""

    class Unreadable(io.StringIO):
        def read(self, *args):
            pytest.fail("table must not be read")

    with pytest.raises(ToytreeError):
        toytree.tree("(a,b);").load_data(
            Unreadable("name\tX\na\t1"), format="table", **options
        )


def test_discovery_contracts_are_scoped_to_data_commands(capsys):
    """Other commands sharing SchemaAction do not inherit data-specific contracts."""
    parser = setup_parsers()
    for command in (
        "set-data",
        "set-node-data",
        "load-data",
        "get-data",
        "get-node-data",
        "distance",
    ):
        with pytest.raises(SystemExit) as error:
            parser.parse_args([command, "--schema"])
        assert error.value.code == 0
        record = json.loads(capsys.readouterr().out)
        assert "contract" in record
        if command == "distance":
            assert "validation" not in record["contract"]
            assert (
                record["contract"]["dependencies"]["similarity"]
                == "quartet or quartet-all"
            )
            assert record["data_format"]["kind"] == "distance-result"
        else:
            assert record["contract"]["validation"]["early"]
            assert record["command"] == f"toytree {command}"


def test_explicit_options_do_not_leak_between_parser_calls():
    """Reusing a parser retains no previous invocation's explicit options."""
    parser = get_data_parser(command="load-data")
    parser.parse_args(["--table", "x", "--separator", "\t"])
    args = parser.parse_args(["--from-json", "data.json"])
    assert not getattr(args, "_explicit_options", ())


@pytest.mark.parametrize(
    "command", ["set-data", "load-data", "get-data", "set-node-data", "get-node-data"]
)
def test_help_examples_execute_and_types_remain_lowercase(
    command, tmp_path, monkeypatch
):
    """Run the actual help examples with their advertised small TSV fixture."""
    import shlex
    import sys

    from toytree.cli.main import main

    original = toytree.tree("((a:1,b:1):1,c:2);")
    original = original.set_node_data(
        "habitat", {0: "forest", 1: "grassland"}, metadata={"type": "categorical"}
    )
    original = original.set_node_data(
        "habitat_probs",
        {0: [0.9, 0.1], 1: [0.2, 0.8]},
        metadata={"type": "probabilities", "state_labels": ["forest", "grassland"]},
    )
    for name in ("TREE.nwk", "annotated.nwk"):
        (tmp_path / name).write_text(portable_newick(original))
    table = (
        "name\tmass\tsample_id\thabitat\thabitat_probs\n"
        "a\t1.5\t001\tforest\t[0.9, 0.1]\n"
        "b\t2.0\t002\tgrassland\t[0.2, 0.8]\n"
    )
    (tmp_path / "traits.tsv").write_text(table)
    (tmp_path / "traits.csv").write_text("name,mass\na,1.5\nb,2.0\n")
    (tmp_path / "data.json").write_text(
        run("get-data", "-i", tmp_path / "TREE.nwk", "--json")
    )
    parser = get_data_parser(command=command)
    help_text = parser.format_help()
    assert "Examples\n--------" in help_text and "Input / Output:" in help_text
    for action in parser._actions:
        if action.metavar:
            assert action.metavar.lower() == action.metavar
    monkeypatch.chdir(tmp_path)
    for line in parser.epilog.replace("\\\n", " ").splitlines():
        if not line.startswith("$ "):
            continue
        payload = ""
        for stage in line[2:].split(" | "):
            tokens = shlex.split(stage)
            if tokens[0] == "cat":
                payload = (tmp_path / tokens[1]).read_text()
                continue
            output = None
            if ">" in tokens:
                position = tokens.index(">")
                output = tmp_path / tokens[position + 1]
                tokens = tokens[:position]
            sink = io.StringIO()
            with (
                io.TextIOWrapper(io.BytesIO(payload.encode())) as source_stream,
                monkeypatch.context() as patch,
            ):
                patch.setattr(sys, "stdin", source_stream)
                patch.setattr(sys, "stdout", sink)
                assert main(shlex.join(tokens[1:])) == 0, stage
            payload = sink.getvalue()
            if output is not None:
                output.write_text(payload)


def test_prepared_values_are_not_parsed_again(source, monkeypatch):
    """Mapping values and note values are parsed once before tree-dependent work."""
    from toytree.data._src import interchange

    original = interchange.parse_value
    seen = []

    def count(text, dtype="auto"):
        seen.append((text, dtype))
        return original(text, dtype)

    monkeypatch.setattr(interchange, "parse_value", count)
    run(
        "set-data",
        "-i",
        source,
        "-f",
        "X",
        "--set",
        "a=3",
        "--default",
        "4",
        "--note",
        "source=survey",
    )
    assert seen.count(("3", "auto")) == 1
    assert seen.count(("4", "auto")) == 1
    assert seen.count(("survey", "auto")) == 1
