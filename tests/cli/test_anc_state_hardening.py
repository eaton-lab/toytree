"""Ancestral preflight, usable results, collisions and staged publication."""

import json

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.cli._anc_state_cli import METHODS, get_parser_anc_state, method_schema
from toytree.cli._anc_state_results import decode_value
from toytree.cli.cli_anc_state import _infer, run_anc_state


def args(*flags):
    """Args."""
    return get_parser_anc_state().parse_args(flags)


@pytest.fixture
def observations(tmp_path):
    """Observations."""
    tree = toytree.rtree.unittree(8, seed=4)
    tree = tree.set_node_data(
        "X",
        dict(enumerate([0, 0, 1, 1, 0, 1, 0, 1])),
        metadata={"type": "categorical", "state_labels": [1, 0]},
    )
    tree = tree.set_node_data(
        "Y", dict(enumerate([0.2, 1.5, -0.8, 3.1, 1.8, -0.3, 0.6, 2.4]))
    )
    path = tmp_path / "tree.nwk"
    tree.write(path, features=["X", "Y"], include_metadata=True)
    return tree, path


@pytest.mark.parametrize(
    "flags,match",
    [
        (["ctmc", "-f", "X", "-n", "0"], "nstates"),
        (["ctmc", "-f", "X", "-n", "2", "--state-labels", "a", "a"], "unique"),
        (["ctmc", "-f", "X", "-n", "2", "--root-prior", ".2", ".2"], "probabilities"),
        (["ctmc", "-f", "X", "-n", "2", "--root-prior", "nan", "1"], "probabilities"),
        (["ctmc", "-f", "X", "-n", "2", "--root-prior", "stationary"], "stationary"),
        (["conjunctive", "-f", "X", "-p", "bad prefix"], "prefix"),
        (["conjunctive", "-f", "X", "-p", "_private"], "prefix"),
        (["conjunctive", "-f", " "], "nonempty"),
        (["hidden-ctmc", "-f", "X", "-n", "2", "--nhidden", "0"], "nhidden"),
        (["hidden-ctmc", "-f", "X", "-n", "2", "--hidden-names", "a"], "length"),
        (
            ["hidden-ctmc", "-f", "X", "-n", "2", "--bounds-rates", "1", "0"],
            "bounds_rates",
        ),
        (["hidden-ctmc", "-f", "X", "-n", "2", "--max-iter", "0"], "max_iter"),
        (["correlated-ctmc", "--features", "X", "X"], "distinct"),
        (["continuous", "-f", "Y", "--bounds-alpha", "0", "20"], "requires --model OU"),
        (
            ["continuous", "-f", "Y", "-m", "OU", "--bounds-r", "-20", "20"],
            "requires --model EB",
        ),
        (
            [
                "multivariate-continuous",
                "--features",
                "X",
                "Y",
                "--selection",
                "scalar",
            ],
            "requires --model OU",
        ),
        (
            ["multivariate-continuous", "--features", "X", "Y", "--root-states", "0"],
            "length",
        ),
        (
            ["continuous-regime", "-f", "Y", "--regime", "g", "--shared", "alpha"],
            "sigma2",
        ),
        (["pic", "-f", "Y", "--epsilon", "nan"], "epsilon"),
        (["pgls", "--formula", "Y ~ X", "--lambda", "-1"], "lambda"),
        (["threshold", "-f", "X", "-n", "2", "--nchains", "1"], "two"),
        (["threshold", "-f", "X", "-n", "2", "--burnin", "10000"], "burnin"),
        (["threshold", "-f", "X", "-n", "2", "--resume"], "storage_path"),
        (
            [
                "threshold",
                "-f",
                "X",
                "-n",
                "2",
                "--resume",
                "--storage-path",
                "chains",
                "--seed",
                "1",
            ],
            "seed",
        ),
        (["threshold", "-f", "X", "-n", "2", "--extension-steps", "100"], "max_steps"),
        (["threshold", "-f", "X", "-n", "2", "--max-steps", "12000"], "storage_path"),
        (["threshold", "-f", "X", "-n", "2", "--thresholds", "1"], "zero"),
        (["threshold", "-f", "X", "-n", "2", "--alpha", "1"], "OU"),
        (
            [
                "threshold",
                "-f",
                "X",
                "-n",
                "2",
                "--root-state",
                "0",
                "--root-model",
                "prior",
            ],
            "either",
        ),
    ],
)
def test_preflight_never_reads_tree(flags, match, monkeypatch, capsys):
    """Preflight never reads tree."""
    import toytree.cli._tree_transport as transport

    monkeypatch.setattr(
        transport,
        "read_tree_auto",
        lambda *a, **k: pytest.fail("tree read before preflight"),
    )
    with pytest.raises((ValueError, toytree.utils.ToytreeError), match=match):
        run_anc_state(args(*flags, "-i", "/missing/tree.nwk"))
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("flag", ["--list", "--json"])
def test_discovery_cannot_be_combined_with_execution(flag):
    """Discovery cannot be combined with execution."""
    with pytest.raises(ValueError, match="discovery"):
        run_anc_state(args(flag, "conjunctive", "-f", "X", "-i", "/missing"))


@pytest.mark.parametrize("metadata_only", [True, False])
@pytest.mark.parametrize(
    "method,flags,feature",
    [
        ("conjunctive", ["-f", "X"], "X_anc"),
        ("pgls", ["--formula", "Y ~ 1"], "Y_anc"),
    ],
)
def test_collision_before_fitting(
    observations, metadata_only, method, flags, feature, monkeypatch
):
    """Collision before fitting."""
    tree, _ = observations
    if metadata_only:
        tree._feature_metadata[feature] = {"notes": {"owner": "user"}}
    else:
        tree.set_node_data(feature, {0: 42}, inplace=True)
    api = METHODS[method]["api"]
    getattr(tree.pcm, api)  # register the lazy public method before patching
    monkeypatch.setattr(
        type(tree.pcm), api, lambda *a, **k: pytest.fail("fit before collision check")
    )
    with pytest.raises(ValueError, match="already exists"):
        _infer(tree, args(method, *flags))


def test_overwrite_replaces_generated_metadata_only(observations):
    """Overwrite replaces generated metadata only."""
    tree, _ = observations
    tree.set_node_data(
        "X_anc", {0: "old"}, metadata={"notes": {"old": 1}}, inplace=True
    )
    before = tree.feature_metadata["X"]
    _infer(tree, args("conjunctive", "-f", "X", "--overwrite-features"))
    assert "old" not in tree.feature_metadata["X_anc"].get("notes", {})
    assert tree.feature_metadata["X"] == before
    assert tree.feature_metadata["X_anc"]["state_labels"] == (1, 0)


def test_same_path_output_preserves_permissions(observations):
    """Same path output preserves permissions."""
    _, path = observations
    path.chmod(0o640)
    run_anc_state(args("conjunctive", "-f", "X", "-i", str(path), "-o", str(path)))
    assert path.stat().st_mode & 0o777 == 0o640
    assert "X_anc" in toytree.tree(path).features
    assert not list(path.parent.glob(".tree.nwk.*"))


@pytest.mark.parametrize("corruption", ["nan", "negative", "index", "missing"])
def test_result_failures_leave_work_tree_unchanged(
    observations, monkeypatch, corruption
):
    """Result failures leave work tree unchanged."""
    tree, _ = observations
    before = tree.write(features=["X", "Y"], include_metadata=True)
    result = tree.pcm.infer_ancestral_states_continuous_ml("Y")
    if corruption == "nan":
        result["data"].iloc[0, 0] = np.nan
    elif corruption == "negative":
        result["data"].iloc[0, 1] = -1
    elif corruption == "index":
        result["data"].index = [0] * tree.nnodes
    else:
        result["data"] = result["data"].iloc[:, :1]
    monkeypatch.setattr(
        type(tree.pcm), METHODS["continuous"]["api"], lambda *a, **k: result
    )
    with pytest.raises(ValueError):
        _infer(tree, args("continuous", "-f", "Y"))
    assert tree.write(features=["X", "Y"], include_metadata=True) == before


def test_posterior_validation_before_any_output(
    observations, monkeypatch, tmp_path, capsys
):
    """Posterior validation before any output."""
    tree, path = observations
    result = tree.pcm.infer_ancestral_states_discrete_ctmc("X", 2, "ER")
    result["data"].at[0, "X_anc_posterior"] = (0.1, 0.1)
    monkeypatch.setattr(type(tree.pcm), METHODS["ctmc"]["api"], lambda *a, **k: result)
    output = tmp_path / "unchanged"
    output.write_text("keep")
    with pytest.raises(toytree.utils.ToytreeError, match="sum"):
        run_anc_state(
            args("ctmc", "-f", "X", "-n", "2", "-i", str(path), "-o", str(output))
        )
    assert output.read_text() == "keep"
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("method", METHODS)
def test_schema_describes_constraints_and_output(method):
    """Discovery advertises method-specific meaning without claiming every table."""
    schema = method_schema(method)
    assert schema["arguments"]["prefix"]["short"] == "-p"
    assert schema["output_contract"]["association"] == "node"
    assert schema["output_contract"]["uncertainty"]
    assert schema["constraints"]["method"]
    assert schema["results"] == ["tree.nwk", "results.json", "nodes.tsv"]
    if method in {"pic", "conjunctive"}:
        assert schema["optional_result_tables"] == []


def test_resolved_settings_and_probability_order(observations, tmp_path):
    """The record distinguishes entered defaults from resolved scientific order."""
    _, path = observations
    bundle = tmp_path / "bundle"
    run_anc_state(
        args(
            "ctmc",
            "-f",
            "X",
            "-n",
            "2",
            "-i",
            str(path),
            "-o",
            str(tmp_path / "out"),
            "--results-dir",
            str(bundle),
        )
    )
    record = json.loads((bundle / "results.json").read_text())
    requested = decode_value(record["settings"])
    effective = decode_value(record["resolved_settings"])
    assert requested["state_labels"] is None
    assert list(effective["state_labels"]) == [1, 0]
    expected = toytree.tree(path).pcm.infer_ancestral_states_discrete_ctmc("X", 2, "ER")
    np.testing.assert_array_equal(
        effective["root_prior"], expected["model_fit"].root_prior
    )
    table = pd.read_csv(bundle / "probabilities.tsv", sep="\t")
    assert table.loc[table.idx == 0, "state"].tolist() == [1, 0]


def test_reject_storage_containing_input_before_inference(observations, monkeypatch):
    """The checkpoint writer may not share a directory containing the tree input."""
    import toytree.cli.cli_anc_state as module

    _, path = observations
    monkeypatch.setattr(module, "_infer", lambda *a: pytest.fail("fitting started"))
    with pytest.raises(ValueError, match="Input must not overlap"):
        run_anc_state(
            args(
                "threshold",
                "-f",
                "X",
                "-n",
                "2",
                "-i",
                str(path),
                "--storage-path",
                str(path.parent),
            )
        )


def test_unusable_covariance_is_rejected(observations, monkeypatch):
    """Corrupted covariance cannot become a plausible marginal-only tree."""
    tree, _ = observations
    tree = tree.set_node_data(
        "Z", dict(enumerate([1.1, -0.4, 2.3, 0.5, -1.8, 0.9, 1.6, 0.3]))
    )
    result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
        ["Y", "Z"], nstarts=1, seed=8
    )
    idx = tree.ntips
    matrix = result["node_covariance"][idx]
    matrix.iloc[0, 1] = matrix.iloc[1, 0] = 1e10
    monkeypatch.setattr(
        type(tree.pcm),
        METHODS["multivariate-continuous"]["api"],
        lambda *a, **k: result,
    )
    with pytest.raises(toytree.utils.ToytreeError, match="semidefinite"):
        _infer(tree, args("multivariate-continuous", "--features", "Y", "Z"))
    assert "Y_anc" not in tree.features


def test_bundle_permissions_and_rollback(observations, tmp_path, monkeypatch):
    """Replacing or restoring an empty bundle directory preserves its permissions."""
    import toytree.cli.cli_anc_state as module

    _, path = observations
    bundle = tmp_path / "private"
    bundle.mkdir(mode=0o700)
    output = tmp_path / "out"
    output.write_text("keep")
    original = module.os.replace

    def fail_output(src, dst):
        if dst == output:
            raise OSError("publication failed")
        original(src, dst)

    monkeypatch.setattr(module.os, "replace", fail_output)
    request = args(
        "conjunctive",
        "-f",
        "X",
        "-i",
        str(path),
        "-o",
        str(output),
        "--results-dir",
        str(bundle),
    )
    with pytest.raises(OSError, match="publication failed"):
        run_anc_state(request)
    assert output.read_text() == "keep"
    assert list(bundle.iterdir()) == []
    assert bundle.stat().st_mode & 0o777 == 0o700
    monkeypatch.setattr(module.os, "replace", original)
    run_anc_state(request)
    assert bundle.stat().st_mode & 0o777 == 0o700
    assert (bundle / "tree.nwk").read_bytes() == output.read_bytes()


@pytest.mark.parametrize("format_", ["nexus", "collection", "stdin"])
def test_tree_input_conventions(observations, tmp_path, capsys, monkeypatch, format_):
    """Metadata, first-tree selection and stdout conventions survive reconstruction."""
    import io

    tree, path = observations
    if format_ == "nexus":
        path = tmp_path / "trees.nex"
        tree.write(path, nexus=True, features=["X", "Y"], include_metadata=True)
    elif format_ == "collection":
        path.write_text(path.read_text() * 2)
    else:
        monkeypatch.setattr(
            "sys.stdin", io.TextIOWrapper(io.BytesIO(path.read_bytes()))
        )
    inputs = [] if format_ == "stdin" else ["-i", str(path)]
    run_anc_state(args("conjunctive", "-f", "X", *inputs, "-o", "-"))
    captured = capsys.readouterr()
    restored = toytree.tree(captured.out)
    assert restored.feature_metadata["X"]["state_labels"] == (1, 0)
    assert "X_anc" in restored.features
    if format_ == "collection":
        assert "first" in captured.err.lower()


def test_ambiguous_method_prefix_is_actionable(capsys):
    """New registry contracts retain explicit ambiguity instead of choosing a model."""
    with pytest.raises(SystemExit) as exc:
        args("c")
    assert exc.value.code == 2
    error = capsys.readouterr().err
    assert "ambiguous" in error
    assert "continuous" in error and "ctmc" in error
