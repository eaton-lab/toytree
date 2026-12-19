"""CLI metadata, typed interchange, conservative imports, and atomic failures."""

import io
import json
import subprocess
import sys
from contextlib import redirect_stdout

import numpy as np
import pytest

import toytree
from toytree.cli._node_data import (
    export_record,
    import_record,
    load_json,
    portable_newick,
)
from toytree.cli.cli_get_node_data import run_get_node_data
from toytree.cli.cli_set_node_data import run_set_node_data
from toytree.cli.subparsers import get_parser_get_node_data, get_parser_set_node_data
from toytree.io.src.trees._values import pack
from toytree.utils import ToytreeError


@pytest.fixture
def source(tmp_path):
    """Create a sparse categorical feature with ordered scientific metadata."""
    tree = toytree.tree("((a:1,b:2):3,c:4);")
    tree = tree.set_node_data(
        "X",
        {0: "A", 1: "B"},
        metadata={
            "state_labels": ["B", "A"],
            "type": "categorical",
            "notes": {"units": "class", "source": "field"},
        },
    )
    path = tmp_path / "tree.nwk"
    path.write_text(portable_newick(tree))
    return path


def run_set(source, *argv):
    """Invoke the real setter parser and runtime while capturing tree output."""
    args = get_parser_set_node_data().parse_args(["-i", str(source), *map(str, argv)])
    out = io.StringIO()
    with redirect_stdout(out):
        run_set_node_data(args)
    return out.getvalue()


def run_get(source, *argv):
    """Invoke the real getter parser and runtime while capturing data output."""
    args = get_parser_get_node_data().parse_args(["-i", str(source), *map(str, argv)])
    out = io.StringIO()
    with redirect_stdout(out):
        run_get_node_data(args)
    return out.getvalue()


def table(tmp_path, text):
    """Write a table fixture in the test directory."""
    path = tmp_path / "data.tsv"
    path.write_text(text)
    return path


def test_metadata_patch_clear_and_inspection(source):
    """Metadata patches retain values, ownership, and unspecified fields."""
    tree = toytree.tree(
        run_set(
            source,
            "-f",
            "X",
            "--association",
            "edge",
            "--note",
            "units=new",
            "--remove-note",
            "source",
        )
    )
    assert tree.feature_metadata["X"] == {
        "association": "edge",
        "state_labels": ("B", "A"),
        "type": "categorical",
        "notes": {"units": "new"},
    }
    assert tree[0].X == "A"
    source.write_text(portable_newick(tree))
    out = run_get(source, "--metadata", "-f", "X")
    for text in ("edge", "('B', 'A')", "'units': 'new'", "absent", "missing"):
        assert text in out
    tree = toytree.tree(run_set(source, "-f", "X", "--clear-metadata"))
    assert tree.feature_metadata["X"] == {"association": "edge"}
    assert tree[1].X == "B"


@pytest.mark.parametrize(
    "argv",
    [
        ["-f", "X", "--state-labels", "A"],
        ["-f", "X", "--edge", "--association", "node"],
        ["-f", "X", "--state-label-dtype", "int"],
        ["-f", "X", "--note", "x=1", "--note", "x=2"],
        ["-f", "X", "--remove-note", "unknown"],
        ["-f", "X", "--note", "bad=(1,2)"],
        ["-f", "idx", "-s", "0=2"],
        ["-f", "children", "-s", "0=2"],
        ["-f", "_height", "-s", "0=2"],
        ["-f", "x", "-s", "0=1", "0=2"],
        ["-f", "x", "-s", "~a=1", "name:a=2"],
        ["-f", "x", "-s", "a={1,2}"],
        ["-f", "x", "-s", "a=1", "--column-dtype", "x=str"],
        ["-f", "X", "--type", "probabilities"],
        ["--from-json", "unused.json", "--edge"],
    ],
)
def test_invalid_edits_do_not_publish(source, tmp_path, argv):
    """Invalid assignments and schemas leave existing destinations untouched."""
    dest = tmp_path / "existing.nwk"
    dest.write_text("original")
    with pytest.raises(ToytreeError):
        run_set(source, *argv, "-o", dest)
    assert dest.read_text() == "original"
    assert not list(tmp_path.glob(".existing.nwk.*"))


def test_validate_only_and_null_default(source, capsys):
    """Validation emits no tree and explicit null defaults create attributes."""
    assert run_set(source, "-f", "Y", "-d", "None", "--validate-only") == ""
    assert "Validated" in capsys.readouterr().err
    tree = toytree.tree(run_set(source, "-f", "Y", "-d", "None"))
    assert all(hasattr(n, "Y") and n.Y is None for n in tree)


@pytest.mark.parametrize("labels,kind", [(["0", "1"], "str"), (["0", "1"], "int")])
def test_label_types_and_probability_order(source, labels, kind):
    """Typed state order survives output and cannot relabel retained vectors."""
    tree = toytree.tree(
        run_set(
            source,
            "-f",
            "P",
            "-s",
            "a=[0.25,0.75]",
            "--dtype",
            "json",
            "--state-labels",
            *labels,
            "--state-label-dtype",
            kind,
            "--type",
            "probabilities",
        )
    )
    assert type(tree.feature_metadata["P"]["state_labels"][0]).__name__ == kind
    source.write_text(portable_newick(tree))
    with pytest.raises(Exception, match="replacing all existing probability"):
        run_set(source, "-f", "P", "--state-labels", "1", "0")
    out = run_get(source, "-f", "P", "-n", "idx:0", "--long")
    assert out.splitlines()[0] == "idx\tname\tfeature\tstate\tprobability"
    assert out.splitlines()[1:] == ["0\ta\tP\t0\t0.25", "0\ta\tP\t1\t0.75"]


def test_literal_table_cells_and_partial_updates(source, tmp_path):
    """Literal empty cells retain their column position during partial updates."""
    path = table(tmp_path, "name\tcode\tvalue\n" "a\t001\t5\n" "b\tNA\t6\n" "c\t\t7\n")
    tree = toytree.tree(run_set(source, "--table", path))
    assert tree[0].code == "001" and tree[1].code == "NA" and tree[2].code is None
    assert [n.value for n in tree[:3]] == [5, 6, 7]
    assert not hasattr(tree[3], "value")
    assert tree[0].X == "A"
    source.write_text(portable_newick(tree))
    path.write_text("name\tvalue\na\t9\n")
    updated = toytree.tree(run_set(source, "--table", path))
    assert updated[0].value == 9 and updated[1].value == 6
    replaced = toytree.tree(run_set(source, "--table", path, "--replace"))
    assert np.isnan(replaced[1].value)


def test_quoted_cells_types_missing_and_large_ints(source, tmp_path):
    """Quoting and declared missing tokens do not damage text or large integers."""
    path = table(
        tmp_path,
        "name,code,text,big,p\n"
        'a,001,"hello, world",9007199254740993,"[0.2, 0.8]"\n'
        "b,NA,,7,null\n",
    )
    tree = toytree.tree(
        run_set(
            source,
            "--table",
            path,
            "--table-sep",
            ",",
            "--column-dtype",
            "p=json",
            "--table-missing",
            "NA",
        )
    )
    assert tree[0].text == "hello, world" and tree[1].text == ""
    assert tree[0].big == 9007199254740993 and type(tree[0].big) is int
    assert tree[1].code is None and tree[0].code == "001"
    assert tree[0].p == [0.2, 0.8] and tree[1].p is None
    tree = toytree.tree(
        run_set(source, "--table", path, "--table-sep", ",", "--column-dtype", "code=str")
    )
    assert tree[0].code == "001"


@pytest.mark.parametrize(
    "text,extra",
    [
        ("idx\tx\tx\n0\t1\t2\n", []),
        ("idx\tx\n0\t1\n0\t2\n", []),
        ("idx\tx\n0\t1\t2\n", []),
        ("idx\tx\n0\t1\n", ["--edge"]),
        ("idx\tx\n0\t1\n", ["--column-dtype", "missing=int"]),
        ("idx\tx\n0\t1\n", ["--column-dtype", "x=int", "--column-dtype", "x=str"]),
    ],
)
def test_table_rejections(source, tmp_path, text, extra):
    """Ambiguous tables and incompatible flags fail before publication."""
    path = table(tmp_path, text)
    with pytest.raises(Exception):
        run_set(source, "--table", path, *extra)


def test_node_queries_and_intersection(source):
    """Indices, literal names, and tip filters have deterministic selection."""
    out = run_get(source, "-f", "name", "-n", "idx:0", "1", "~c", "-t")
    assert out.splitlines()[1:] == ["0\ta", "1\tb", "2\tc"]
    assert run_get(source, "-f", "name", "-n", "4", "-t").strip() == "name"
    source.write_text("(001:1,0:1);")
    out = run_get(source, "-f", "name", "-n", "name:0")
    assert out.splitlines()[1:] == ["1\t0"]


def test_inherit_precedence_and_unmatched(source, tmp_path, capsys):
    """Descendant assignments take precedence and unmatched rows are reported."""
    tree = toytree.tree(run_set(source, "-f", "y", "-s", "4=2", "0=3", "--inherit"))
    assert tree[0].y == 3 and all(n.y == 2 for n in tree if n.idx != 0)
    path = table(tmp_path, "name\ty\na\t1\nabsent\t2\n")
    tree = toytree.tree(run_set(source, "--table", path, "--table-allow-unmatched"))
    assert tree[0].y == 1
    assert "ignored unmatched query" in capsys.readouterr().err


def test_lossless_json_sparse_types_and_duplicate_names(source, tmp_path):
    """Repeated JSON/Newick cycles retain exact values and attribute presence."""
    tree = toytree.tree("((a,a),c);")
    values = [
        9007199254740993,
        -0.0,
        (None, {"v": [float("inf"), float("nan"), "001"]}),
        None,
    ]
    tree = tree.set_node_data(
        "V", dict(enumerate(values)), metadata={"association": "edge"}
    )
    source.write_text(portable_newick(tree))
    text = run_get(source, "--json", "-N")
    record = load_json(text)
    assert "V" not in record["nodes"][4]["values"]
    path = tmp_path / "data.json"
    path.write_text(text)
    actual = toytree.tree(run_set(source, "--from-json", path))
    for n, old in zip(actual, tree):
        assert hasattr(n, "V") == hasattr(old, "V")
        if hasattr(old, "V"):
            assert pack(n.V) == pack(old.V)
    assert actual.feature_metadata == tree.feature_metadata
    source.write_text(portable_newick(actual))
    assert run_get(source, "--json", "-N") == text
    assert "9007199254740993" in run_get(source, "-f", "V")


def test_json_filtered_import_absence_metadata_and_readonly(source):
    """Selected JSON records restore absence and metadata without editing indices."""
    tree = toytree.tree(source)
    record = export_record(tree, [tree[2]], ["X"])
    modified = tree.set_node_data("X", {2: "A"})
    result = import_record(modified, record)
    assert not hasattr(result[2], "X") and result[0].X == "A"
    meta = export_record(tree, [], ["X"], True)
    meta["metadata"]["X"] = pack({"association": "edge"})
    result = import_record(tree, meta)
    assert result[0].X == "A" and result.feature_metadata["X"] == {
        "association": "edge"
    }
    readonly = export_record(tree, list(tree), ["idx", "height"])
    readonly["nodes"][0]["values"]["idx"] = pack(999)
    readonly["nodes"][0]["values"]["height"] = pack(999)
    result = import_record(tree, readonly)
    assert result[0].idx == 0 and result[0].height == tree[0].height


def test_json_partial_probability_reorder_rejected(source):
    """Imported partial vectors cannot change the meaning of retained components."""
    tree = toytree.tree(source).set_node_data(
        "P",
        {0: (0.2, 0.8), 1: (0.4, 0.6)},
        metadata={"state_labels": ["A", "B"], "type": "probabilities"},
    )
    record = export_record(tree, [tree[0]], ["P"])
    record["metadata"]["P"] = pack(
        {"state_labels": ["B", "A"], "type": "probabilities"}
    )
    with pytest.raises(Exception, match="replacing all existing probability"):
        import_record(tree, record)


@pytest.mark.parametrize(
    "mutation",
    [
        lambda r: r.update(schema_version=2),
        lambda r: r.update(schema_version=True),
        lambda r: r.update(kind="other"),
        lambda r: r["tree"][0].update(name="wrong"),
        lambda r: r["tree"][-1]["children"].reverse(),
        lambda r: r["nodes"].append(r["nodes"][0]),
        lambda r: r["nodes"][0].update(idx=True),
        lambda r: r["nodes"][0]["values"].update(X=["bad", 1]),
        lambda r: r["metadata"].update(X=pack({"bad": 1})),
    ],
)
def test_bad_json_unchanged_output(source, tmp_path, mutation):
    """Reject malformed records without replacing a destination."""
    record = load_json(run_get(source, "-f", "X", "--json"))
    mutation(record)
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(record))
    dest = tmp_path / "out.nwk"
    dest.write_text("unchanged")
    with pytest.raises(Exception):
        run_set(source, "--from-json", path, "-o", dest)
    assert dest.read_text() == "unchanged"


def test_duplicate_json_keys(source, tmp_path):
    """Strict JSON parsing rejects duplicate keys and untyped nonfinite literals."""
    with pytest.raises(Exception, match="Duplicate JSON"):
        load_json('{"a": 1, "a": 2}')
    with pytest.raises(Exception, match="Nonfinite JSON"):
        load_json('{"a": NaN}')


def cli(args, data=None):
    """Run the installed module entrypoint with real byte streams."""
    return subprocess.run(
        [sys.executable, "-m", "toytree.cli.main", *map(str, args)],
        input=data,
        capture_output=True,
        check=False,
    )


def test_stdio_metadata_and_json_parity(source, tmp_path):
    """File, stdin, stdout, and metadata transport agree semantically."""
    result = cli(["set-node-data", "-i", source, "-f", "Y", "-s", "0=1", "-o", "-"])
    assert result.returncode == 0, result.stderr
    metadata = cli(["set-node-data", "-i", source, "-f", "Y", "-s", "0=1"])
    assert metadata.returncode == 0, metadata.stderr
    assert (
        portable_newick(toytree.tree(metadata.stdout.decode())).encode()
        == result.stdout
    )
    out = cli(["get-node-data", "--json", "-o", "-"], metadata.stdout)
    assert out.returncode == 0, out.stderr
    treepath = tmp_path / "result.nwk"
    treepath.write_bytes(result.stdout)
    restored = cli(["set-node-data", "-i", treepath, "--from-json", "-"], out.stdout)
    assert restored.returncode == 0, restored.stderr
    assert restored.stdout == result.stdout
    both = cli(["set-node-data", "--from-json", "-"], out.stdout)
    assert (
        both.returncode != 0 and not both.stdout and b"both read stdin" in both.stderr
    )
    tablein = cli(["set-node-data", "-i", source, "--table", "-"], b"name\ty\na\t3\n")
    assert tablein.returncode == 0, tablein.stderr
    assert toytree.tree(tablein.stdout.decode())[0].y == 3


@pytest.mark.parametrize("command", ["set-node-data", "get-node-data"])
def test_help_schema_lazy(command):
    """Help and schema discovery avoid scientific and drawing imports."""
    script = f"""
import sys
from toytree.cli.main import main
try:
    main("{command} --schema")
except SystemExit as e:
    assert e.code == 0
assert not any(m in sys.modules for m in ('pandas', 'numpy', 'toyplot', 'scipy'))
"""
    result = subprocess.run([sys.executable, "-c", script], capture_output=True)
    assert result.returncode == 0, result.stderr
    record = json.loads(result.stdout)
    assert record["kind"] == "toytree.cli-schema"
    result = cli([command, "-h"])
    assert result.returncode == 0
    assert b"Examples\n--------" in result.stdout and b"Options:" in result.stdout
    assert b"--schema" in result.stdout


def test_atomic_publication_failure(source, tmp_path, monkeypatch):
    """A failed atomic replacement leaves the old file and no staging debris."""
    from toytree.cli import _node_data

    dest = tmp_path / "existing.tsv"
    dest.write_text("original")

    def fail(*args):
        raise OSError("simulated publication failure")

    monkeypatch.setattr(_node_data.os, "replace", fail)
    with pytest.raises(OSError):
        run_get(source, "-o", dest)
    assert dest.read_text() == "original"
    assert not list(tmp_path.glob(".existing.tsv.*"))


@pytest.mark.parametrize(
    "kind,text,expected",
    [
        ("str", "001", "001"),
        ("int", "001", 1),
        ("float", "-0", -0.0),
        ("bool", "false", False),
        ("json", '{"a":[null,true,1]}', {"a": [None, True, 1]}),
        ("auto", "001", "001"),
        ("auto", "-0", -0.0),
    ],
)
def test_explicit_assignment_types(source, kind, text, expected):
    """Explicit types and conservative assignment inference survive Newick."""
    tree = toytree.tree(run_set(source, "-f", "V", "--dtype", kind, "-s", f"a={text}"))
    assert pack(tree[0].V) == pack(expected)


def test_mixed_numeric_column_cannot_round_large_integers(source, tmp_path):
    """Ambiguous mixed floats and large integers require an explicit conversion."""
    path = table(tmp_path, "idx\tx\n0\t9007199254740993\n1\t1.5\n")
    tree = toytree.tree(run_set(source, "--table", path))
    assert tree[0].x == "9007199254740993" and tree[1].x == "1.5"


def test_metadata_counts_and_nulls(source):
    """Coverage distinguishes absent attributes from explicit missing values."""
    tree = toytree.tree(source).set_node_data("V", {0: None, 1: float("nan"), 2: 1})
    source.write_text(portable_newick(tree))
    from toytree.cli.cli_get_node_data import _metadata_rows

    row = _metadata_rows(tree, list(tree), ["V"])[0]
    assert (row["present"], row["missing"], row["absent"]) == (3, 2, 2)
    assert row["association"] == "node"
    assert run_get(source, "--metadata", "-f", "V", "-n", "0")


def test_metadata_output_still_checks_text_portability(source, tmp_path):
    """Metadata transport does not bypass portable scientific metadata rules."""
    destination = tmp_path / "existing.nwk"
    destination.write_bytes(b"original")
    with pytest.raises(ToytreeError, match="notes"):
        run_set(source, "-f", "X", "--note", "bad=(1,2)", "-o", destination)
    assert destination.read_bytes() == b"original"


def test_metadata_json_only_can_be_reimported(source, tmp_path):
    """Generated metadata-only records have no values and preserve interpretation."""
    text = run_get(source, "--metadata", "--json", "-f", "X")
    assert json.loads(text)["nodes"] == []
    path = tmp_path / "meta.json"
    path.write_text(text)
    output = toytree.tree(run_set(source, "--from-json", path))
    original = toytree.tree(source)
    assert output.feature_metadata == original.feature_metadata
    assert output[0].X == "A" and not hasattr(output[2], "X")


def test_json_exact_float_corpus_and_typed_containers(source, tmp_path):
    """CLI JSON cycles preserve finite bits, signed zero, containers, and infinities."""
    rng = np.random.default_rng(931)
    values = rng.integers(0, np.iinfo(np.uint64).max, 100, dtype=np.uint64).view(
        np.float64
    )
    corpus = [float(v) for v in values] + [
        np.nextafter(0.0, 1.0),
        np.nextafter(1.0, 2.0),
        -0.0,
        float("inf"),
        float("-inf"),
        float("nan"),
    ]
    tree = toytree.tree(source).set_node_data(
        "V", {0: (corpus, {}, [], (), "", "NA", True)}
    )
    source.write_text(portable_newick(tree))
    record = run_get(source, "--json", "-f", "V", "--float-format", "%.2f")
    path = tmp_path / "data.json"
    path.write_text(record)
    restored = toytree.tree(run_set(source, "--from-json", path))
    assert pack(restored[0].V) == pack(tree[0].V)
    source.write_text(portable_newick(restored))
    assert run_get(source, "--json", "-f", "V") == record


def test_table_validation_is_transactional_across_columns(source, tmp_path):
    """A late invalid feature leaves both the input and output file intact."""
    before = source.read_bytes()
    path = table(tmp_path, "idx\tY\tX\n0\t123\tunknown\n")
    with pytest.raises(ToytreeError, match="absent from state_labels"):
        run_set(source, "--table", path, "-o", source)
    assert source.read_bytes() == before


def test_publication_preserves_existing_file_mode(source, tmp_path):
    """Atomic publication preserves the destination's access permissions."""
    dest = tmp_path / "output.tsv"
    dest.write_text("previous")
    dest.chmod(0o640)
    assert run_get(source, "-f", "X", "-o", dest) == ""
    assert dest.stat().st_mode & 0o777 == 0o640
    assert dest.read_text().splitlines()[0] == "\tX"


def test_metadata_without_any_attribute_is_not_silently_lost(source, tmp_path):
    """Deleting every observation must not silently discard its feature schema."""
    record = load_json(run_get(source, "-f", "X", "--json"))
    for row in record["nodes"]:
        row["values"] = {}
    path = tmp_path / "absent.json"
    path.write_text(json.dumps(record))
    dest = tmp_path / "existing.nwk"
    dest.write_text("original")
    with pytest.raises(ToytreeError, match="without stored feature attributes"):
        run_set(source, "--from-json", path, "-o", dest)
    assert dest.read_text() == "original"
