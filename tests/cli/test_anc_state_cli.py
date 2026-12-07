"""Public API adapters, typed output, and failure-safe publication."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.cli._anc_state_cli import METHODS, get_parser_anc_state
from toytree.cli._anc_state_results import decode_value, encode_value
from toytree.cli._tree_transport import read_tree_auto
from toytree.cli.cli_anc_state import run_anc_state
from toytree.cli.main import main


@pytest.fixture
def observed(tmp_path):
    """Observed."""
    tree = toytree.rtree.unittree(8, seed=12)
    for name, values in dict(
        X=["B", "B", "A", "B", "A", "A", "B", "A"],
        Y=["A", "B", "B", "A", "A", "B", "A", "B"],
        C=[0.2, 1.5, -0.8, 3.1, 1.8, -0.3, 0.6, 2.4],
        D=[1.1, -0.4, 2.3, 0.5, -1.8, 0.9, 1.6, 0.3],
    ).items():
        tree.set_node_data(
            name,
            dict(enumerate(values)),
            metadata={"state_labels": ["B", "A"]} if name in {"X", "Y"} else {},
            inplace=True,
        )
    tree.set_node_data(
        "group",
        {i: "g1" if i % 3 else "g2" for i in range(tree.nnodes)},
        edge=True,
        inplace=True,
    )
    path = tmp_path / "input.nwk"
    tree.write(path, features=["X", "Y", "C", "D", "group"], include_metadata=True)
    return path


def options(method, observed, tmp_path, *extra):
    """Options."""
    return get_parser_anc_state().parse_args(
        [method, "-i", str(observed), "-o", str(tmp_path / "out.nwk"), *extra]
    )


@pytest.mark.parametrize("states,marker", [([1, 0], "-1"), (["1", "0"], "unknown"), ([1.0, 0.0], "-1")])
def test_conjunctive_marker_dtype_and_prefix(states, marker, tmp_path, capsys):
    """Convert CLI markers according to state identity and preserve null defaults."""
    tree = toytree.tree("((a,b),c);").set_node_data("X", dict(enumerate(states)))
    path = tmp_path / "in.nwk"
    tree.write(path, features=["X"], include_metadata=True)
    run_anc_state(options(
        "conjunctive", path, tmp_path, "-f", "X", "--unlabeled-state", marker,
        "--prefix", "groups", "--stats",
    ))
    out = toytree.tree(tmp_path / "out.nwk")
    expected = marker if isinstance(states[0], str) else int(marker)
    assert out.treenode.groups_X_anc == expected
    assert type(out.treenode.groups_X_anc) is type(expected)
    assert out.feature_metadata["groups_X_anc"]["state_labels"][-1] == expected
    assert out.feature_metadata["groups_X_anc"]["notes"]["unlabeled_state"] == expected
    assert "anc-state conjunctive" in capsys.readouterr().err
    before = (tmp_path / "out.nwk").read_bytes()
    with pytest.raises(ValueError, match="already exists"):
        run_anc_state(options("conjunctive", tmp_path / "out.nwk", tmp_path, "-f", "X", "--prefix", "groups"))
    assert (tmp_path / "out.nwk").read_bytes() == before


CASES = [
    ("conjunctive", ["-f", "X"], dict(data="X")),
    (
        "conjunctive", ["-f", "X", "--unlabeled-state", "unknown"],
        dict(data="X", unlabeled_state="unknown"),
    ),
    ("ctmc", ["-f", "X", "-n", "2"], dict(data="X", nstates=2, model="ER")),
    (
        "hidden-ctmc",
        ["-f", "X", "-n", "2", "--nstarts", "1", "--seed", "8"],
        dict(data="X", nstates=2, nstarts=1, seed=8),
    ),
    (
        "correlated-ctmc",
        ["--features", "X", "Y", "--nstarts", "1", "--seed", "8"],
        dict(data=["X", "Y"], nstarts=1, seed=8),
    ),
    (
        "threshold",
        [
            "-f",
            "X",
            "-n",
            "2",
            "--nchains",
            "2",
            "--nsteps",
            "50",
            "--burnin",
            "10",
            "--seed",
            "8",
        ],
        dict(data="X", nstates=2, nchains=2, nsteps=50, burnin=10, seed=8),
    ),
    ("continuous", ["-f", "C"], dict(data="C")),
    (
        "continuous-regime",
        ["-f", "C", "--regime", "group", "--nstarts", "1", "--seed", "8"],
        dict(data="C", regime="group", nstarts=1, seed=8),
    ),
    (
        "multivariate-continuous",
        ["--features", "C", "D", "--nstarts", "1", "--seed", "8"],
        dict(data=["C", "D"], nstarts=1, seed=8),
    ),
    ("pic", ["-f", "C"], dict(trait="C")),
    ("pgls", ["--formula", "C ~ D", "--lambda", "1"], dict(formula="C ~ D", lambda_=1)),
]


@pytest.mark.parametrize("method,flags,kwargs", CASES)
def test_all_methods_match_public_api(method, flags, kwargs, observed, tmp_path):
    """All methods match public api."""
    expected_tree = toytree.tree(observed)
    expected = getattr(expected_tree.pcm, METHODS[method]["api"])(**kwargs)
    expected_frame = expected.to_frame() if method == "pic" else expected["data"]
    dest = tmp_path / "results"
    run_anc_state(
        options(method, observed, tmp_path, *flags, "--results-dir", str(dest))
    )
    record = json.loads((dest / "results.json").read_text())
    result = decode_value(record["results"])
    pd.testing.assert_frame_equal(
        result["data"], expected_frame, check_dtype=False, check_index_type=False
    )
    actual = toytree.tree(tmp_path / "out.nwk")
    for source, target in record["output_features"].items():
        observed_values = actual.get_node_data(target)
        expected_values = expected_frame[source]
        # Text round trips preserve missingness, not pandas' None/NaN sentinel.
        pd.testing.assert_series_equal(
            observed_values.isna(),
            expected_values.isna(),
            check_names=False,
            check_index_type=False,
        )
        pd.testing.assert_series_equal(
            observed_values.dropna(),
            expected_values.dropna(),
            check_names=False,
            check_dtype=False,
            check_index_type=False,
        )
    assert actual.feature_metadata["group"]["association"] == "edge"
    assert (
        actual.feature_metadata[next(iter(record["output_features"].values()))][
            "association"
        ]
        == "node"
    )
    assert set(record["files"]) == {i.name for i in dest.iterdir()}
    assert (dest / "tree.nwk").read_bytes() == (tmp_path / "out.nwk").read_bytes()
    if method == "correlated-ctmc":
        pd.testing.assert_frame_equal(
            result["joint_posterior"],
            expected["joint_posterior"],
            check_dtype=False,
            check_index_type=False,
        )
        assert (
            len(pd.read_csv(dest / "joint-posterior.tsv", sep="\t"))
            == actual.nnodes * 4
        )
    if method == "multivariate-continuous":
        for idx, matrix in result["node_covariance"].items():
            pd.testing.assert_frame_equal(matrix, expected["node_covariance"][idx])
        assert (
            len(pd.read_csv(dest / "node-covariance.tsv", sep="\t"))
            == actual.nnodes * 4
        )
    if method == "threshold":
        assert (dest / "probability-diagnostics.tsv").exists()
        fit = decode_value(record["model_fit"])
        assert "group_liability_draws" not in fit
        assert fit["complete"]
    if method in {"pic", "conjunctive"}:
        assert decode_value(record["model_fit"]) is None


@pytest.mark.parametrize("method", METHODS)
def test_help_and_schema_without_required_data(method, capsys):
    """Help and schema without required data."""
    parser = get_parser_anc_state()
    with pytest.raises(SystemExit) as err:
        parser.parse_args([method, "--schema"])
    assert err.value.code == 0
    assert json.loads(capsys.readouterr().out)["method"] == method
    with pytest.raises(SystemExit):
        parser.parse_args([method, "-h"])
    helptext = capsys.readouterr().out
    assert "Input / Output:" in helptext and "Examples\n--------" in helptext
    assert "--input path" in helptext
    assert "INPUT" not in helptext and "%(prog)" not in helptext


def test_registry_discovery_and_removed_syntax(capsys):
    """Registry discovery and removed syntax."""
    assert main("anc-state --list --json") == 0
    assert {i["method"] for i in json.loads(capsys.readouterr().out)} == set(METHODS)
    with pytest.raises(SystemExit):
        main("anc-state-discrete --help")
    assert "use 'toytree anc-state ctmc'" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main("anc-state co -h")
    assert "ambiguous method prefix" in capsys.readouterr().err
    with pytest.raises(SystemExit) as err:
        main("anc ct -h")
    assert err.value.code == 0


def test_collision_prefix_and_metadata(observed, tmp_path):
    """Collision prefix and metadata."""
    args = options("ctmc", observed, tmp_path, "-f", "X", "-n", "2")
    run_anc_state(args)
    original = args.output.read_bytes()
    args.input = str(args.output)
    with pytest.raises(ValueError, match="already exists"):
        run_anc_state(args)
    assert args.output.read_bytes() == original
    args.prefix = "other"
    run_anc_state(args)
    tree = read_tree_auto(str(args.output))
    assert "X_anc" in tree.features and "other_X_anc" in tree.features
    assert tree.feature_metadata["other_X_anc_posterior"]["state_labels"] == ("B", "A")
    args.prefix = None
    args.overwrite_features = True
    run_anc_state(args)


@pytest.mark.parametrize("labels", [("1", "01"), (9, 3)])
def test_explicit_label_types(labels, tmp_path):
    """Explicit label types."""
    tree = toytree.tree("((a:1,b:1):1,c:2);")
    tree.set_node_data(
        "X",
        dict(enumerate([labels[0], labels[1], labels[0]])),
        metadata={"state_labels": labels},
        inplace=True,
    )
    source = tmp_path / "input.nwk"
    tree.write(source, features=["X"], include_metadata=True)
    run_anc_state(
        options(
            "ctmc",
            source,
            tmp_path,
            "-f",
            "X",
            "-n",
            "2",
            "--state-labels",
            *map(str, labels),
        )
    )
    actual = toytree.tree(tmp_path / "out.nwk")
    assert actual.feature_metadata["X_anc_posterior"]["state_labels"] == labels


def test_typed_json_nested_values_and_multiindex():
    """Typed json nested values and multiindex."""
    idx = pd.MultiIndex.from_tuples([(2, "01"), (5, 7)], names=["idx", "state"])
    frame = pd.DataFrame(
        {"value": [(-0.0, np.inf, None), (np.nan, 2**70, "a\t\nb")], "empty": ["", ""]},
        index=idx,
    )
    frame.attrs["state_labels"] = ("01", "7")
    decoded = decode_value(json.loads(json.dumps(encode_value(frame), allow_nan=False)))
    pd.testing.assert_frame_equal(decoded, frame)
    assert np.signbit(decoded.iloc[0, 0][0])
    assert decoded.attrs == frame.attrs


def test_output_validation_before_inference(observed, tmp_path, monkeypatch):
    """Output validation before inference."""
    import toytree.cli.cli_anc_state as module

    monkeypatch.setattr(
        module, "_infer", lambda *a: pytest.fail("inference must not start")
    )
    args = options(
        "ctmc", observed, tmp_path, "-f", "X", "-n", "2", "--results-dir", str(tmp_path)
    )
    with pytest.raises(ValueError, match="new or empty"):
        run_anc_state(args)
    args.results_dir = tmp_path / "new"
    args.output = args.results_dir / "tree.nwk"
    with pytest.raises(ValueError):
        run_anc_state(args)


def test_serialization_failure_preserves_destinations(observed, tmp_path, monkeypatch):
    """Serialization failure preserves destinations."""
    import toytree.cli._anc_state_results as module

    args = options(
        "ctmc",
        observed,
        tmp_path,
        "-f",
        "X",
        "-n",
        "2",
        "--results-dir",
        str(tmp_path / "results"),
    )
    args.output.write_text("keep")
    args.results_dir.mkdir()
    monkeypatch.setattr(
        module,
        "encode_value",
        lambda *a: (_ for _ in ()).throw(ValueError("serialization failed")),
    )
    with pytest.raises(ValueError, match="serialization failed"):
        run_anc_state(args)
    assert args.output.read_text() == "keep"
    assert list(args.results_dir.iterdir()) == []


def test_stdio_pipeline_and_stats(observed, tmp_path):
    """Stdio pipeline and stats."""
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "toytree.cli.main",
            "anc-state",
            "ctmc",
            "-f",
            "X",
            "-n",
            "2",
            "-o",
            "-",
            "--stats",
        ],
        input=observed.read_bytes(),
        capture_output=True,
    )
    assert result.returncode == 0, result.stderr.decode()
    assert "X_anc" in toytree.tree(result.stdout.decode()).features
    assert b"log_likelihood:" in result.stderr
    assert b"log_likelihood:" not in result.stdout


def test_threshold_storage_resume_and_incomplete(observed, tmp_path, monkeypatch):
    """Threshold storage resume and incomplete."""
    from toytree.pcm.src.threshold import _threshold_sampler as kernel

    controls = [
        "-f",
        "X",
        "-n",
        "2",
        "--nchains",
        "2",
        "--nsteps",
        "50",
        "--burnin",
        "10",
        "--storage-path",
        str(tmp_path / "chains"),
        "--checkpoint-interval",
        "5",
    ]
    args = options(
        "threshold",
        observed,
        tmp_path,
        *controls,
        "--seed",
        "8",
        "--results-dir",
        str(tmp_path / "summaries"),
    )
    args.output.write_text("keep")
    original = kernel._sweep
    count = 0

    def fail_once(*items):
        nonlocal count
        count += 1
        if count == 12:
            raise toytree.utils.ToytreeError("interrupted sweep")
        return original(*items)

    monkeypatch.setattr(kernel, "_sweep", fail_once)
    with pytest.raises(toytree.utils.ToytreeError, match="incomplete"):
        run_anc_state(args)
    assert args.output.read_text() == "keep"
    assert not args.results_dir.exists()
    assert any(args.storage_path.iterdir())
    monkeypatch.setattr(kernel, "_sweep", original)
    args.seed = None
    args.resume = True
    run_anc_state(args)
    resumed = toytree.tree(args.output)
    clean = options("threshold", observed, tmp_path, *controls, "--seed", "8")
    clean.storage_path = None
    run_anc_state(clean)
    for feature in ["X_anc", "X_anc_posterior", "X_liability_mean"]:
        pd.testing.assert_series_equal(
            resumed.get_node_data(feature),
            toytree.tree(clean.output).get_node_data(feature),
        )
    fit = decode_value(
        json.loads((args.results_dir / "results.json").read_text())["model_fit"]
    )
    assert fit["storage_path"] == str(args.storage_path.resolve())
    # A completed resume reads checkpoints without drawing again.
    args.results_dir = tmp_path / "resumed-again"
    monkeypatch.setattr(
        kernel, "_sweep", lambda *a: pytest.fail("completed run must not sample")
    )
    run_anc_state(args)
    args.seed = 8
    with pytest.raises(toytree.utils.ToytreeError, match="seed"):
        args.results_dir = tmp_path / "bad-resume"
        run_anc_state(args)


@pytest.mark.parametrize("relationship", ["same", "child", "parent"])
def test_checkpoint_destination_overlap(observed, tmp_path, relationship):
    """Checkpoint destination overlap."""
    args = options("threshold", observed, tmp_path, "-f", "X", "-n", "2")
    args.storage_path = tmp_path / "storage"
    args.results_dir = {
        "same": args.storage_path,
        "child": args.storage_path / "report",
        "parent": tmp_path,
    }[relationship]
    with pytest.raises(ValueError):
        run_anc_state(args)


def test_result_publication_rollback(observed, tmp_path, monkeypatch):
    """Result publication rollback."""
    import toytree.cli.cli_anc_state as module

    args = options(
        "ctmc",
        observed,
        tmp_path,
        "-f",
        "X",
        "-n",
        "2",
        "--results-dir",
        str(tmp_path / "report"),
    )
    args.output.write_text("original")
    args.results_dir.mkdir()
    original = module.os.replace

    def fail_output(src, dst):
        if dst == args.output:
            raise OSError("destination unavailable")
        original(src, dst)

    monkeypatch.setattr(module.os, "replace", fail_output)
    with pytest.raises(OSError, match="unavailable"):
        run_anc_state(args)
    assert args.output.read_text() == "original"
    assert list(args.results_dir.iterdir()) == []
    assert not list(tmp_path.glob(".anc-*"))


def test_object_scalars_do_not_coerce_to_float_in_json():
    """Object scalars do not coerce to float in json."""
    frame = pd.DataFrame({"value": pd.Series([2**65, None, -0.0, "01"], dtype=object)})
    restored = decode_value(encode_value(frame))
    assert type(restored.value[0]) is int
    assert restored.value[1] is None
    assert np.signbit(restored.value[2])
    pd.testing.assert_frame_equal(restored, frame)


def test_duplicate_names_use_node_indices(observed, tmp_path):
    """Duplicate names use node indices."""
    tree = toytree.tree(observed)
    tree.set_node_data(
        "name",
        {i: "" if i % 2 else "duplicate" for i in range(tree.nnodes)},
        inplace=True,
    )
    tree.write(observed, features=["X"], include_metadata=True)
    expected = tree.pcm.infer_ancestral_states_discrete_ctmc("X", 2, "ER")["data"]
    run_anc_state(options("ctmc", observed, tmp_path, "-f", "X", "-n", "2"))
    actual = toytree.tree(tmp_path / "out.nwk")
    pd.testing.assert_series_equal(
        actual.get_node_data("X_anc"), expected.X_anc, check_index_type=False
    )


def test_lazy_discovery():
    """Lazy discovery."""
    script = """
import contextlib, io, sys
from toytree.cli.main import main
from toytree.cli._anc_state_cli import METHODS
with contextlib.redirect_stdout(io.StringIO()):
    main('anc-state --list --json')
    for method in METHODS:
        try:
            main('anc-state ' + method + ' --schema')
        except SystemExit as exc:
            assert exc.code == 0
assert not any(x in sys.modules for x in ('numpy', 'pandas', 'scipy', 'toyplot'))
assert not any(x.startswith('toytree.pcm') for x in sys.modules)
"""
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
