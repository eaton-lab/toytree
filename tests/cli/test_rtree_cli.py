"""Public simulation parity, transport, and discovery for nested rtree commands."""

import inspect
import io
import math
import shlex
import subprocess
import sys
from contextlib import redirect_stderr, redirect_stdout

import pytest

import toytree
from toytree.cli._rtree_cli import FUNCTIONS, RATE_PIPELINE
from toytree.cli._tree_transport import read_tree_auto
from toytree.cli.cli_rtree import run_rtree
from toytree.cli.main import main
from toytree.cli.subparsers import get_parser_rtree
from toytree.utils import ToytreeError


def run(command):
    """Capture a standalone simulation command."""
    args = get_parser_rtree().parse_args(shlex.split(command))
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        run_rtree(args)
    return out.getvalue(), err.getvalue()


def assert_tree(actual, expected, features=()):
    """Compare ordered structural position, independent of node naming."""
    left, right = list(actual.traverse("preorder")), list(expected.traverse("preorder"))
    assert len(left) == len(right)
    for a, b in zip(left, right):
        assert len(a.children) == len(b.children)
        assert a.name == b.name
        assert a.dist == b.dist
        for feature in features:
            av, bv = getattr(a, feature), getattr(b, feature)
            assert type(av) is type(bv)
            if isinstance(bv, float) and math.isnan(bv):
                assert math.isnan(av)
            else:
                assert av == bv


GENERATOR_CASES = [
    ("random-topology", "-n 9", {"ntips": 9}),
    ("random-topology", "-n 9 --model pda", {"ntips": 9, "model": "pda"}),
    ("unittree", "-n 9 --treeheight 3.5", {"ntips": 9, "treeheight": 3.5}),
    ("imbtree", "-n 9 --treeheight 3.5", {"ntips": 9, "treeheight": 3.5}),
    ("baltree", "-n 9 --treeheight 3.5", {"ntips": 9, "treeheight": 3.5}),
    (
        "coalescent-tree",
        "-n 9 --Ne 250 --ploidy 1",
        {"nsample": 9, "Ne": 250, "ploidy": 1},
    ),
    (
        "bd-conditioned",
        "-n 9 --crown-age 4 --death-rate .2",
        {"ntips": 9, "crown_age": 4, "death_rate": 0.2},
    ),
    (
        "bd-conditioned",
        "-n 9 --origin-age 4",
        {"ntips": 9, "origin_age": 4},
    ),
    (
        "bd-process",
        "--stop-ntips 9 --death-rate .2",
        {"stop_ntips": 9, "death_rate": 0.2},
    ),
    (
        "bd-process",
        "--stop-time 2.5 --start crown",
        {"stop_time": 2.5, "start": "crown"},
    ),
]


@pytest.mark.parametrize("method,options,kwargs", GENERATOR_CASES)
@pytest.mark.parametrize("randomize", [None, True, False])
def test_generators_match_python(method, options, kwargs, randomize):
    """Match ordered trees and label defaults to seeded public calls."""
    kwargs = dict(kwargs, seed=7)
    if randomize is not None:
        options += " --shuffle" if randomize else " --no-shuffle"
        kwargs["randomize_labels"] = randomize
    expected = getattr(toytree.rtree, FUNCTIONS[method])(**kwargs)
    if method == "bd-process":
        expected = expected.reconstructed_tree
    text, err = run(f"{method} {options} --seed 7")
    assert err == ""
    assert_tree(toytree.tree(text), expected)


RATE_CASES = [
    ("strict", "--mean-rate .01", {"mean_rate": 0.01}),
    (
        "discrete",
        "--category-rates .01 .1 --category-weights .8 .2",
        {"category_rates": [0.01, 0.1], "category_weights": [0.8, 0.2]},
    ),
    (
        "uncorrelated-lognormal",
        "--sigma .5 --mean-rate .01",
        {"sigma": 0.5, "mean_rate": 0.01},
    ),
    (
        "autocorrelated-lognormal",
        "--sigma .5 --mean-rate .01",
        {"sigma": 0.5, "mean_rate": 0.01},
    ),
]


@pytest.mark.parametrize("model,options,kwargs", RATE_CASES)
@pytest.mark.parametrize("stem", [0, 2.5])
def test_rate_features_and_input_metadata(tmp_path, model, options, kwargs, stem):
    """Preserve rates, durations, sparse input features, and root stems."""
    tree = toytree.tree(f"((a:0,b:2):1,c:3):{stem};")
    tree[0].custom = (1, "001", None)
    tree = tree.set_node_data(
        "measurement",
        default=1.5,
        metadata={"association": "edge", "notes": {"units": "m"}},
    )
    source, dest = tmp_path / "in.nwk", tmp_path / "out.tree"
    tree.write(source, features=["custom", "measurement"], include_metadata=True)
    expected = toytree.rtree.simulate_branch_rates(
        tree, model.replace("-", "_"), seed=456, **kwargs
    )
    text, err = run(
        f"simulate-branch-rates -i {source} --model {model} {options} "
        f"--seed 456 -o {dest}"
    )
    assert text == err == ""
    restored = read_tree_auto(str(dest))
    features = ["time", "rate", "expected_substitutions"]
    if model == "discrete":
        features += ["rate_category"]
    if model.startswith("autocorrelated"):
        features += ["start_rate", "end_rate"]
    assert_tree(restored, expected, features)
    assert restored[0].custom == (1, "001", None)
    assert not hasattr(restored[1], "custom")
    assert restored.feature_metadata == expected.feature_metadata
    assert all(node.measurement == 1.5 for node in restored)


@pytest.mark.parametrize(
    "model", ["uncorrelated_lognormal", "autocorrelated_lognormal"]
)
def test_python_model_spelling(model):
    """Accept Python model names as well as hyphenated CLI names."""
    out, _ = run(f"simulate-branch-rates -i '(a:1,b:1);' --model {model} --sigma 0")
    assert toytree.tree(out)[0].rate == 1


def test_explicit_names_and_metadata_default():
    """Honor explicit labels and preserve typed feature data by default."""
    out, _ = run("unittree -n 3 --names A B C --seed 7")
    assert toytree.tree(out).get_tip_labels() == ["A", "B", "C"]
    out, _ = run("simulate-branch-rates -i '(a:1,b:1);' --model strict")
    assert "rate" in toytree.tree(out).features


def test_internal_labels_and_stdout_dash():
    """Restore custom internal labels and route explicit dash to stdout."""
    out, _ = run(
        "simulate-branch-rates -i '((a:1,b:1)95:1,c:2);' --model strict -I clade -o -"
    )
    assert toytree.tree(out)[3].clade == "95"


def test_extinction_complete_and_stats(tmp_path):
    """Keep extinct histories available and separate statistics from trees."""
    command = (
        "bd-process --birth-rate 0 --death-rate 1 --stop-time 100 "
        "--no-survive --seed 7 --stats"
    )
    out, err = run(command + " --complete")
    assert toytree.tree(out).ntips == 1
    assert "stop_reason=extinction" in err and "restarts=0" in err
    dest = tmp_path / "tree.nwk"
    dest.write_text("keep me")
    with pytest.raises(ToytreeError, match="--complete"):
        run(command + f" -o {dest}")
    assert dest.read_text() == "keep me"


@pytest.mark.parametrize(
    "command",
    [
        "--method unittree -n 4",
        "-n 4",
        "bdtree",
        "b",
        "birth",
        "unknown",
        "unittree",
        "coalescent-tree",
        "random-topology --model pda",
        "bd-process",
        "bd-process --stop-time 1 --stop-ntips 4",
        "bd-conditioned -n 4",
        "bd-conditioned -n 4 --crown-age 1 --origin-age 2",
        "random-topology -n 4 --Ne 100",
        "coalescent-tree -n 4 --treeheight 2",
        "simulate-branch-rates --mean-rate 1",
    ],
)
def test_parser_errors(command):
    """Reject missing, conflicting, obsolete, or wrong-method arguments."""
    with pytest.raises(SystemExit):
        get_parser_rtree().parse_args(shlex.split(command))


@pytest.mark.parametrize(
    "options",
    [
        "--model strict --sigma 1",
        "--model strict --category-rates 1 2",
        "--model discrete",
        "--model discrete --category-rates -1",
        "--model discrete --category-rates 1 2 --category-weights .5 .6",
        "--model discrete --category-rates 1 2 --mean-rate 2",
        "--model uncorrelated-lognormal",
        "--model autocorrelated-lognormal --sigma -1",
    ],
)
def test_rate_errors_do_not_modify_destination(tmp_path, options):
    """Validate scientific parameters before writing any output."""
    dest = tmp_path / "tree.nwk"
    dest.write_text("keep me")
    with pytest.raises(ToytreeError):
        run(f"simulate-branch-rates -i '(a:1,b:1);' {options} -o {dest}")
    assert dest.read_text() == "keep me"


def test_unsupported_metadata_does_not_modify_destination(tmp_path, monkeypatch):
    """Serialize supported metadata before touching an existing file."""
    tree = toytree.tree("(a:1,b:1);")
    tree[0].unsupported = object()
    monkeypatch.setattr(
        "toytree.cli._tree_transport.read_tree_auto", lambda *a, **k: tree
    )
    dest = tmp_path / "tree.nwk"
    dest.write_text("keep me")
    with pytest.raises((ToytreeError, ValueError, TypeError)):
        run(f"simulate-branch-rates -i unused --model strict -o {dest}")
    assert dest.read_text() == "keep me"


def test_overview_and_prefix(capsys):
    """Display bare-command help and resolve unambiguous prefixes."""
    assert main("rtree") == 0
    assert "Topologies and shapes:" in capsys.readouterr().out
    assert main("rt u -n 4 --seed 1") == 0
    assert toytree.tree(capsys.readouterr().out).ntips == 4


def test_all_public_functions_and_parameters_exposed():
    """Fail when a public method or parameter is added without CLI coverage."""
    public = {
        name
        for name in toytree.rtree.__all__
        if inspect.isfunction(getattr(toytree.rtree, name))
    }
    assert set(FUNCTIONS.values()) == public
    parser = get_parser_rtree()
    methods = next(a for a in parser._actions if a.dest == "method").choices
    for method, function in FUNCTIONS.items():
        exposed = set(methods[method].get_default("_rtree_parameters"))
        if method == "simulate-branch-rates":
            exposed.add("tree")
        assert exposed == set(
            inspect.signature(getattr(toytree.rtree, function)).parameters
        )
        text = methods[method].format_help()
        assert "Input / Output:" in text and "Examples\n--------" in text
        assert "%(prog)s" not in text and "{strict," not in text


def cli(argv, data=None):
    """Run the public executable with optional piped bytes."""
    result = subprocess.run(
        [sys.executable, "-m", "toytree.cli.main", *argv],
        input=data,
        capture_output=True,
        check=True,
    )
    assert result.stderr == b""
    return result.stdout


def test_documented_pipeline_colors_saved_rates(tmp_path):
    """Run the documented metadata Newick -> SVG pipeline."""
    segments = RATE_PIPELINE.replace("\\\n", "").split("|")
    data = None
    for segment in segments:
        args = shlex.split(segment)[1:]
        if args[0] == "draw":
            args[-1] = str(tmp_path / "figure.svg")
        data = cli(args, data)
        if args[0] == "rtree" and args[1] == "simulate-branch-rates":
            tree = toytree.tree(data.decode())
            assert len({node.rate for node in tree}) > 1
    svg = (tmp_path / "figure.svg").read_text()
    assert "<svg" in svg
    import re

    colors = set(re.findall(r"stroke:(rgb\([^;]+\))", svg))
    assert len(colors) > 1


def test_metadata_stdout_and_input(tmp_path):
    """Read metadata stdin and write typed Newick with converted distances."""
    metadata = cli(["rtree", "unittree", "-n", "4", "--seed", "7", "-o", "-"])
    output = cli(
        ["rtree", "simulate-branch-rates", "--model", "strict", "--mean-rate", "2"],
        metadata,
    )
    tree = toytree.tree(output.decode())
    assert all(node.rate == 2 for node in tree)
    assert tree.treenode.height == 2


@pytest.mark.parametrize(
    "old,new,options",
    [
        ("birth-death-process", "bd-process", "--stop-ntips 6"),
        ("birth-death-conditioned-tree", "bd-conditioned", "-n 6 --crown-age 3"),
    ],
)
@pytest.mark.parametrize("shuffle", [True, False])
def test_legacy_spellings_match_short_commands(old, new, options, shuffle):
    """Hidden aliases preserve seeded output while dispatching canonical methods."""
    legacy_flag = "--randomize-labels" if shuffle else "--no-randomize-labels"
    flag = "--shuffle" if shuffle else "--no-shuffle"
    old_output = run(f"{old} {options} --seed 7 {legacy_flag}")
    assert old_output == run(f"{new} {options} --seed 7 {flag}")
    args = get_parser_rtree().parse_args(shlex.split(f"{old} {options}"))
    assert args.method == new


def test_short_birth_death_prefixes_and_help(capsys):
    """Short names are discoverable; ambiguous prefixes cannot select a model."""
    assert main("rtree") == 0
    overview = capsys.readouterr().out
    assert "bd-process" in overview and "bd-conditioned" in overview
    assert "birth-death-process" not in overview
    assert "birth-death-conditioned-tree" not in overview
    assert "extant-tip stop" in overview and "crown or origin age" in overview
    parser = get_parser_rtree()
    assert parser.parse_args(["bd-p", "--stop-ntips", "5"]).method == "bd-process"
    assert (
        parser.parse_args(["bd-c", "-n", "5", "--crown-age", "2"]).method
        == "bd-conditioned"
    )
    with pytest.raises(SystemExit) as exc:
        main("rtree bd -h")
    assert exc.value.code == 2
    assert "ambiguous method prefix" in capsys.readouterr().err
    methods = next(a for a in parser._actions if a.dest == "method").choices
    for method in FUNCTIONS:
        text = methods[method].format_help()
        assert "--randomize-labels" not in text
        assert "--no-randomize-labels" not in text
        if method != "simulate-branch-rates":
            assert "--shuffle, --no-shuffle" in text


@pytest.mark.parametrize("enabled", [True, False])
def test_short_survival_flags_and_legacy_aliases(enabled):
    """Short and old survival switches forward the same inference setting."""
    short = "--survive" if enabled else "--no-survive"
    old = "--condition-on-survival" if enabled else "--no-condition-on-survival"
    options = "bd-process --stop-time 2 --death-rate .5 --seed 7 --complete --stats"
    assert run(f"{options} {short}") == run(f"{options} {old}")
    args = get_parser_rtree().parse_args(shlex.split(f"{options} {short}"))
    assert args.condition_on_survival is enabled
    if enabled:
        assert run(options) == run(f"{options} {short}")
    methods = next(a for a in get_parser_rtree()._actions if a.dest == "method").choices
    help_text = methods["bd-process"].format_help()
    assert "--survive, --no-survive" in help_text
    assert "--condition-on-survival" not in help_text
    assert "--no-condition-on-survival" not in help_text


@pytest.mark.parametrize(
    "method,options",
    [
        ("bd-process", "--stop-ntips 9 --stats"),
        ("bd-conditioned", "-n 9 --crown-age 3"),
    ],
)
def test_short_birth_and_death_rates_match_long_flags(method, options):
    """Short rate flags retain seeded results and never select binary transport."""
    short = run(f"{method} {options} -b 1.2 -d .3 --seed 7")
    assert short == run(f"{method} {options} --birth-rate 1.2 --death-rate .3 --seed 7")
    assert toytree.tree(short[0]).ntips == 9
    parser = get_parser_rtree()
    args = parser.parse_args(shlex.split(f"{method} {options} -b 1.2 -d .3"))
    assert args.birth_rate == 1.2 and args.death_rate == 0.3
    methods = next(a for a in parser._actions if a.dest == "method").choices
    text = methods[method].format_help()
    assert "-b, --birth-rate float" in text and "-d, --death-rate float" in text
    assert "--binary-out" not in text
