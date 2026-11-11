"""Nested rooting parity, metadata preservation, mapping, and pipeline tests."""

import io
import math
import re
import shlex
import subprocess
import sys
from contextlib import redirect_stderr, redirect_stdout

import numpy as np
import pytest

import toytree
from toytree.cli._root_cli import MAD_PIPELINE, METHODS
from toytree.cli._tree_transport import read_tree_auto
from toytree.cli.cli_root import _load_imap, run_root
from toytree.cli.main import main
from toytree.cli.subparsers import get_parser_root
from toytree.utils import ToytreeError


@pytest.fixture
def inputs(tmp_path):
    """Create typed node and edge features and a rooted species tree."""
    tree = toytree.tree("((a:1,b:2)80:2,(c:3,d:1)70:1);")
    tree = tree.set_node_data(
        "tag",
        {node.idx: f"edge{node.idx}" for node in tree},
        metadata={"association": "edge", "notes": {"source": "example"}},
    )
    tree[0].custom = (2**80, "001", None, {"x": [True, 0.1]})
    source = tmp_path / "tree.nwk"
    tree.write(source, features=["tag", "custom"], include_metadata=True)
    species = tmp_path / "species.nwk"
    species.write_text("((a:1,b:1):1,(c:1,d:1):1);")
    return tree, source, species


def run(command):
    """Capture output from a parsed method without invoking a shell."""
    args = get_parser_root().parse_args(shlex.split(command))
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        run_root(args)
    return out.getvalue(), err.getvalue()


def assert_tree(actual, expected):
    """Compare ordered structure, typed features, and scientific metadata."""
    assert actual.nnodes == expected.nnodes
    assert actual.feature_metadata == expected.feature_metadata
    assert actual.edge_features == expected.edge_features
    features = set(expected.features) - {"idx", "height"}
    assert set(actual.features) == set(expected.features)
    for a, b in zip(actual.traverse("preorder"), expected.traverse("preorder")):
        assert len(a.children) == len(b.children)
        for key in features:
            assert hasattr(a, key) == hasattr(b, key)
            if not hasattr(b, key):
                continue
            left, right = getattr(a, key), getattr(b, key)
            if isinstance(right, (float, np.floating)) and math.isnan(right):
                assert math.isnan(left)
            else:
                assert left == right
                if not isinstance(right, np.generic):
                    assert type(left) is type(right)


def expected_tree(tree, species, method, store=False):
    """Apply the equivalent public API operation."""
    if method == "outgroup":
        return tree.root("a", root_dist=0.25)
    if method == "midpoint":
        return tree.mod.root_on_midpoint()
    if method == "unroot":
        return tree.unroot()
    if method == "mad":
        result = tree.mod.root_on_minimal_ancestor_deviation()
        return result if store else result.remove_features("MAD", "MAD_root_prob")
    return tree.mod.root_on_minimal_dlc(toytree.tree(species), store_scores=store)


@pytest.mark.parametrize("method", METHODS)
def test_methods_match_python_and_preserve_data(inputs, tmp_path, method):
    """Keep API topology, lengths, support, ownership, and typed values."""
    tree, source, species = inputs
    dest = tmp_path / "result.tree"
    options = " --nodes a --root-dist .25" if method == "outgroup" else ""
    if method == "dlc":
        options += f" --species-tree {species}"
    out, err = run(
        f"{method} -i {source} -o {dest}{options}"
    )
    assert out == err == ""
    result = read_tree_auto(str(dest))
    assert_tree(result, expected_tree(tree, species, method))
    assert result.get_nodes("a")[0].custom == tree.get_nodes("a")[0].custom
    before = tree.distance.get_tip_distance_matrix()
    after = result.distance.get_tip_distance_matrix()
    old_names, new_names = tree.get_tip_labels(), result.get_tip_labels()
    order = [new_names.index(name) for name in old_names]
    np.testing.assert_allclose(after[np.ix_(order, order)], before)


@pytest.mark.parametrize("method", ["mad", "dlc"])
@pytest.mark.parametrize("stats", [False, True])
@pytest.mark.parametrize("store", [False, True])
def test_reporting_independent_of_score_retention(inputs, method, stats, store):
    """Reporting affects stderr while score retention affects tree features."""
    tree, source, species = inputs
    options = f" --species-tree {species}" if method == "dlc" else ""
    options += " --stats" if stats else ""
    options += " --store-scores" if store else ""
    out, err = run(f"{method} -i {source}{options}")
    result = toytree.tree(out)
    assert_tree(result, expected_tree(tree, species, method, store))
    assert (method.upper() in result.features) == store
    assert bool(err) == stats
    if stats:
        assert (
            "best_score=" if method == "dlc" else "minimal_ancestor_deviation="
        ) in err
    assert "metadata_v2=" in out


@pytest.mark.parametrize("query", ["a", "0", "~^a$"])
def test_query_forms_and_constrained_mad(inputs, query):
    """Names, integer indices, and regex queries select the same edge."""
    tree, source, _ = inputs
    out, _ = run(f"mad -i {source} --nodes {query} --min-dist 1e-10 --store-scores")
    assert_tree(
        toytree.tree(out),
        tree.mod.root_on_minimal_ancestor_deviation("a", min_dist=1e-10),
    )


@pytest.mark.parametrize("distance", [0, 0.5, 1])
def test_outgroup_root_distance_boundaries(inputs, distance):
    """Explicit placement allows both ends of the selected edge."""
    tree, source, _ = inputs
    out, _ = run(f"outgroup -i {source} -n a --root-dist {distance}")
    assert_tree(toytree.tree(out), tree.root("a", root_dist=distance))


def test_mrca_and_existing_root_default(inputs):
    """MRCA selection preserves the existing position on the chosen split."""
    tree, source, _ = inputs
    out, _ = run(f"outgroup -i {source} -n a b")
    assert_tree(toytree.tree(out), tree.root("a", "b"))


@pytest.mark.parametrize("method", ["outgroup", "midpoint", "mad", "dlc", "unroot"])
def test_explicit_edge_features(inputs, method):
    """Additional declared edge features are registered before every method."""
    tree, source, species = inputs
    tree = tree.set_node_data("extra", {n.idx: n.idx + 0.5 for n in tree})
    tree.write(source, features=["tag", "custom", "extra"], include_metadata=True)
    tree.edge_features |= {"extra"}
    options = " -n a --root-dist .25" if method == "outgroup" else ""
    if method == "dlc":
        options = f" --species-tree {species}"
    out, _ = run(f"{method} -i {source} --edge-features extra{options}")
    assert_tree(toytree.tree(out), expected_tree(tree, species, method))


def test_internal_labels_and_stdout_dash():
    """Internal feature labels and explicit stdout survive typed export."""
    out, _ = run("outgroup -i '((a:1,b:2)X:2,c:3);' -I clade -n a -o -")
    expected = toytree.tree("((a:1,b:2)X:2,c:3);", internal_labels="clade").root("a")
    assert_tree(toytree.tree(out), expected)


@pytest.mark.parametrize("mode", ["table", "delimiter", "exact"])
def test_dlc_mapping_and_weights(tmp_path, mode):
    """All mapping modes agree with weighted public reconciliation."""
    labels = ["a|1", "b|1", "c|1", "d|1"] if mode != "exact" else list("abcd")
    tree = toytree.tree(
        f"(({labels[0]}:1,{labels[1]}:2):1,{labels[2]}:3,{labels[3]}:2);"
    )
    source, species = tmp_path / "gene.nwk", tmp_path / "species.nwk"
    tree.write(source)
    species.write_text("((a:1,b:1):1,(c:1,d:1):1);")
    imap = dict(zip(labels, "abcd"))
    options = ""
    if mode == "table":
        mapping = tmp_path / "mapping.csv"
        mapping.write_text("\n".join(f"{gene},{sp}" for gene, sp in imap.items()))
        options = f" --imap {mapping} --imap-sep ,"
    elif mode == "delimiter":
        options = " --delim '\\|' --delim-idxs 0"
    out, _ = run(
        f"dlc -i {source} --species-tree {species}{options} "
        "--weight-duplications 2 --weight-losses .5 "
        "--weight-coalescences 1 --store-scores"
    )
    expected = tree.mod.root_on_minimal_dlc(
        toytree.tree(species),
        imap=imap,
        weight_duplications=2,
        weight_losses=0.5,
        weight_coalescences=1,
        store_scores=True,
    )
    assert_tree(toytree.tree(out), expected)


def test_mapping_literal_na_and_duplicate_rows(tmp_path):
    """Keep numeric-looking/NA names and accept repeated identical mappings."""
    path = tmp_path / "map.tsv"
    path.write_text("NA\t001\nNA\t001\nnull\tNA\n")
    assert _load_imap(path, "\t") == {"NA": "001", "null": "NA"}


@pytest.mark.parametrize("rows", ["a\tx\na\ty\n", "a\t\n", "\tx\n", "a\n"])
def test_invalid_mapping_rows(tmp_path, rows):
    """Reject empty or conflicting entries instead of discarding them."""
    path = tmp_path / "map.tsv"
    path.write_text(rows)
    with pytest.raises((ValueError, ToytreeError)):
        _load_imap(path, "\t")


@pytest.mark.parametrize(
    "command",
    [
        "-i TREE -n a",
        "--mad",
        "--dlc",
        "outgroup",
        "outgroup -n",
        "dlc",
        "m",
        "unknown",
        "midpoint --nodes a",
        "mad --root-dist 1",
        "unroot --store-scores",
        "outgroup -n a --include-metadata",
        "midpoint --no-include-metadata",
        "mad --exclude-features",
        "dlc --species-tree SPECIES --wdup 2",
        "dlc --species-tree SPECIES --imap MAPPING --delim _",
    ],
)
def test_invalid_or_removed_syntax(command):
    """Keep method pages focused and reject legacy options."""
    with pytest.raises(SystemExit):
        get_parser_root().parse_args(shlex.split(command))


@pytest.mark.parametrize(
    "options",
    [
        "--imap-sep ,",
        "--delim-idxs 0",
        "--delim-join _",
        "--delim ''",
        "--delim [",
        "--delim _ --delim-idxs 5",
        "--weight-losses -1",
        "--weight-coalescences nan",
    ],
)
def test_mapping_validation_before_output(inputs, tmp_path, options):
    """Invalid mappings and weights leave an existing destination untouched."""
    _, source, species = inputs
    dest = tmp_path / "result"
    dest.write_text("keep me")
    with pytest.raises((ValueError, ToytreeError, re.error)):
        run(f"dlc -i {source} --species-tree {species} {options} -o {dest}")
    assert dest.read_text() == "keep me"


@pytest.mark.parametrize("body", ["a\ta\n", "a\tz\nb\tb\nc\tc\nd\td\n"])
def test_incomplete_and_unknown_species_mapping(inputs, tmp_path, body):
    """Require mappings for all genes and existing species names."""
    _, source, species = inputs
    mapping = tmp_path / "map.tsv"
    mapping.write_text(body)
    with pytest.raises((ValueError, ToytreeError)):
        run(f"dlc -i {source} --species-tree {species} --imap {mapping}")


@pytest.mark.parametrize(
    "command",
    [
        "outgroup -i '(a:1,b:1,c:1);' -n a --root-dist 2",
        "midpoint -i '(a:0,b:0,c:0);'",
        "midpoint -i '(a:-1,b:1,c:1);'",
        "mad -i '(a:1,b:2,c:3);' --min-dist 0",
        "unroot -i '(a:1,b:1);'",
        "dlc -i - --species-tree -",
    ],
)
def test_invalid_tree_or_placement_does_not_write(tmp_path, command):
    """Reject invalid lengths, placement, and conflicting stdin use safely."""
    dest = tmp_path / "result"
    dest.write_text("keep me")
    with pytest.raises((ValueError, ToytreeError)):
        run(command + f" -o {dest}")
    assert dest.read_text() == "keep me"


def test_unserializable_feature_leaves_destination(inputs, tmp_path, monkeypatch):
    """Complete metadata serialization before opening the output file."""
    tree, _, _ = inputs
    tree[0].bad = object()
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto", lambda *a, **k: tree
    )
    dest = tmp_path / "result"
    dest.write_text("keep me")
    with pytest.raises((ValueError, TypeError, ToytreeError)):
        run(f"midpoint -i unused -o {dest}")
    assert dest.read_text() == "keep me"


def test_overview_prefixes_and_help(capsys):
    """Show overview and focused help without a redundant choice list."""
    assert main("root") == 0
    assert "Methods:" in capsys.readouterr().out
    parser = get_parser_root()
    methods = next(a for a in parser._actions if a.dest == "method").choices
    for name in METHODS:
        text = methods[name].format_help()
        assert "Input / Output:" in text and "Examples\n--------" in text
        assert "%(prog)s" not in text and "--exclude-features" not in text
    assert parser.parse_args(["mi"]).method == "midpoint"
    assert parser.parse_args(["ma"]).method == "mad"
    with pytest.raises(SystemExit) as exc:
        main("roo out -h")
    assert exc.value.code == 0
    assert "root outgroup [options]" in capsys.readouterr().out


def cli(argv, data=None):
    """Run the public entrypoint with optional piped bytes."""
    return subprocess.run(
        [sys.executable, "-m", "toytree.cli.main", *argv],
        input=data,
        capture_output=True,
        check=True,
    )


def test_metadata_pipeline_and_io_conversion(inputs):
    """Metadata input and typed Newick compose with ordinary io conversion."""
    tree, source, _ = inputs
    metadata = cli(["root", "outgroup", "-i", str(source), "-n", "a", "-o", "-"])
    restored = cli(["root", "midpoint"], metadata.stdout)
    assert restored.stderr == b""
    assert_tree(
        toytree.tree(restored.stdout.decode()), tree.root("a").mod.root_on_midpoint()
    )
    ordinary_values = toytree.tree(restored.stdout.decode()).remove_features("custom")
    ordinary_input = ordinary_values.write(features=["tag"], include_metadata=True)
    plain = cli(["io", "--no-include-metadata"], ordinary_input.encode())
    assert b"metadata_v2=" not in plain.stdout
    stripped = cli(["io", "-x"], restored.stdout)
    assert "tag" not in toytree.tree(stripped.stdout.decode()).features


@pytest.mark.parametrize("method", ["mad", "dlc"])
def test_cli_statistics_are_opt_in(inputs, method):
    """Do not leak library INFO summaries through the executable's stderr."""
    _, source, species = inputs
    args = ["root", method, "-i", str(source)]
    if method == "dlc":
        args += ["--species-tree", str(species)]
    assert cli(args).stderr == b""
    report = cli(args + ["--stats"]).stderr.decode()
    assert "=" in report and "INFO" not in report


def test_documented_score_drawing_pipeline(inputs, tmp_path):
    """Render saved MAD scores as varying edge colors in an SVG."""
    _, source, _ = inputs
    dest = tmp_path / "rooted.svg"
    commands = (
        MAD_PIPELINE.replace("\\\n", "")
        .replace("TREE.nwk", str(source))
        .replace("rooted.svg", str(dest))
        .split("|")
    )
    data = None
    for command in commands:
        result = cli(shlex.split(command)[1:], data)
        data = result.stdout
    svg = dest.read_text()
    assert "<svg" in svg
    assert len(set(re.findall(r"stroke:(rgb\([^;]+\))", svg))) > 1
