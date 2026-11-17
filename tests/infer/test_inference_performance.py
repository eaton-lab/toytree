"""Differential checks against the captured pre-optimization estimators."""

import importlib.util
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.utils import ToytreeError


@pytest.fixture(scope="module")
def baseline():
    """Load reference functions without altering production modules."""
    path = (
        Path(__file__).resolve().parents[2]
        / "validation/inference_performance/baseline.py"
    )
    spec = importlib.util.spec_from_file_location("performance_baseline", path)
    mod = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot

    exec_snapshot(spec, mod)
    return mod.load()


@pytest.mark.parametrize("n", [3, 4, 8, 30, 140])
@pytest.mark.parametrize("kind", ["random", "ties", "zero", "additive", "unbalanced"])
def test_joining_reference(baseline, n, kind):
    """Cross block boundaries and preserve traversal-sensitive resolutions."""
    rng = np.random.default_rng(n)
    if kind in ("additive", "unbalanced"):
        tree = (
            toytree.rtree.imbtree(n)
            if kind == "unbalanced"
            else toytree.rtree.unittree(n, seed=n)
        )
        data = tree.distance.get_tip_distance_matrix()
    else:
        data = rng.random((n, n))
        data = (data + data.T) / 2
        if kind == "ties":
            data = np.round(data * 3)
        if kind == "zero":
            data[:] = 0
        np.fill_diagonal(data, 0)
    original = data.copy()
    for name, new in [
        ("nj", toytree.infer.matrix_to_nj),
        ("bionj", toytree.infer.matrix_to_bionj),
        ("upgma", toytree.infer.matrix_to_upgma),
    ]:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            old = baseline[name](data)
            actual = new(data)
        assert old.get_topology_id() == actual.get_topology_id()
        assert old.get_tip_labels() == actual.get_tip_labels()
        np.testing.assert_allclose(
            old.get_node_data("dist"),
            actual.get_node_data("dist"),
            rtol=1e-12,
            atol=1e-12,
        )
    np.testing.assert_array_equal(data, original)


@pytest.mark.parametrize("model", ["p", "JC69", "K80", "F81", "TN93"])
@pytest.mark.parametrize("ambiguity", ["missing", "fractional"])
@pytest.mark.parametrize("deletion", ["pairwise", "complete"])
def test_prepared_corrections(baseline, model, ambiguity, deletion):
    """Match ordered counting, frequency reports, missingness and boundaries."""
    data = toytree.Alignment(
        {"a": "ACGTRNACGT" * 5, "b": "ACGYANACGT" * 5, "c": "ACGTV-ACGT" * 5}
    )
    columns = np.random.default_rng(15).integers(0, data.nsites, data.nsites)
    prepared = PreparedAlignment(*_alignment(data, "fractional")).select_sites(columns)
    for frequency in (
        [None, "pairwise", [0.4, 0.2, 0.2, 0.2]] if model in ["F81", "TN93"] else [None]
    ):
        kw = dict(
            model=model,
            ambiguity=ambiguity,
            deletion=deletion,
            base_frequencies=frequency,
            full=True,
            on_invalid="nan",
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            old = baseline["distance"](data.select_sites(columns), **kw)
            new = toytree.infer.sequence_distance_matrix(prepared, **kw)
        for key, value in old.items():
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, new[key])
            else:
                assert value == new[key]


@pytest.mark.parametrize("model", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("deletion", ["pairwise", "complete"])
def test_prepared_likelihood(baseline, model, deletion):
    """Preserve likelihood optimization and per-pair diagnostics."""
    data = toytree.Alignment(
        {"a": "ACGTRNACGT" * 5, "b": "ACGYANACGT" * 5, "c": "ACGTV-ACGT" * 5}
    )
    prepared = PreparedAlignment(*_alignment(data, "fractional"))
    for ambiguity in ["missing", "likelihood"]:
        kw = dict(
            model=model,
            deletion=deletion,
            ambiguity=ambiguity,
            full=True,
            on_invalid="nan",
        )
        if model == "GTR":
            kw["exchangeabilities"] = [1, 3, 1, 1, 2, 1]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            old = baseline["ml"](data, **kw)
            actual = toytree.infer.sequence_distance_matrix_ml(prepared, **kw)
        for key, value in old.items():
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, actual[key])


@pytest.mark.parametrize("method", ["nj", "bionj"])
@pytest.mark.parametrize("procedure", ["correction", "likelihood"])
def test_bootstrap_reference(baseline, method, procedure):
    """Retain ordered draws, successful trees, failure accounting and warnings."""
    for data in [
        toytree.Alignment({"a": "ACGT", "b": "ACGN", "c": "ANGT"}),
        toytree.rtree.unittree(
            8, treeheight=0.05, seed=5
        ).pcm.simulate_sequence_alignment(nsites=100, seed=7, return_type="alignment"),
    ]:
        kw = dict(
            method=method,
            distance_method=procedure,
            nreplicates=15,
            seed=2,
            on_failure="report",
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            old = baseline["bootstrap"](data, **kw)
            actual = toytree.infer.bootstrap_distance_tree(data, **kw)
        if procedure == "correction":
            pd.testing.assert_frame_equal(old["replicates"], actual["replicates"])
            pairs = zip(old["trees"], actual["trees"])
            assert old["support_denominator"] == actual["support_denominator"]
        else:
            # Shared-model initialization introduces an additional verified fit.
            # Compare every surviving JC69 endpoint to the historical pairwise
            # estimator; verify any new rejection through explicit resampling.
            old_trees = dict(
                zip(old["replicates"].index[old["replicates"].success], old["trees"])
            )
            new_trees = dict(
                zip(
                    actual["replicates"].index[actual["replicates"].success],
                    actual["trees"],
                )
            )
            assert set(new_trees) <= set(old_trees)
            rng = np.random.default_rng(2)
            for idx in range(15):
                columns = rng.integers(0, data.nsites, size=data.nsites)
                if idx in old_trees and idx not in new_trees:
                    error = actual["replicates"].loc[idx, "error"]
                    assert error.startswith(
                        "Preliminary shared-model estimation failed:"
                    )
                    with pytest.raises(ToytreeError, match="Preliminary shared-model"):
                        toytree.infer.infer_distance_tree(
                            data.select_sites(columns),
                            distance_method="likelihood",
                            method=method,
                            branch_lengths="joining",
                        )
            assert actual["support_denominator"] == len(new_trees)
            pairs = ((old_trees[idx], tree) for idx, tree in new_trees.items())
        for a, b in pairs:
            assert a.get_topology_id() == b.get_topology_id()
            np.testing.assert_allclose(
                a.get_node_data("dist"), b.get_node_data("dist"), atol=1e-12
            )


@pytest.mark.parametrize("shape", ["balanced", "unbalanced"])
def test_signed_diagnostics(baseline, shape):
    """Compare signed sums independently of tree-height conventions."""
    tree = (
        toytree.rtree.imbtree(40)
        if shape == "unbalanced"
        else toytree.rtree.unittree(40, seed=12)
    )
    matrix = tree.distance.get_tip_distance_matrix(df=True)
    for node in tree:
        if node.idx % 3 == 0:
            node._dist *= -1
    tree.treenode._dist = 19
    old = baseline["diagnostics"](tree, matrix)
    new = toytree.infer.distance_tree_diagnostics(tree, matrix)
    for key in ["observed", "fitted", "residuals"]:
        pd.testing.assert_frame_equal(old[key], new[key])
    for key in [
        "rmse",
        "mae",
        "max_abs_error",
        "negative_edge_count",
        "min_edge_length",
    ]:
        assert new[key] == pytest.approx(old[key])


@pytest.mark.parametrize("scale", [1e-200, 1.0, 1e200])
def test_joining_extreme_reference(baseline, scale):
    """Scaling and duplicate observations preserve the reference resolution."""
    data = np.array([[0, 0, 2, 3], [0, 0, 2, 3], [2, 2, 0, 1], [3, 3, 1, 0.0]]) * scale
    for name, method in [
        ("nj", toytree.infer.matrix_to_nj),
        ("bionj", toytree.infer.matrix_to_bionj),
        ("upgma", toytree.infer.matrix_to_upgma),
    ]:
        old, new = baseline[name](data), method(data)
        assert old.get_topology_id() == new.get_topology_id()
        np.testing.assert_allclose(
            old.get_node_data("dist") / scale,
            new.get_node_data("dist") / scale,
            atol=1e-12,
        )


def test_workflow_reference(baseline):
    """Sharing validated matrices does not alter stage results or support."""
    tree = toytree.rtree.unittree(8, treeheight=0.08, seed=12)
    alignment = tree.pcm.simulate_sequence_alignment(
        nsites=150, seed=12, return_type="alignment"
    )
    options = dict(nreplicates=4, seed=31, on_failure="report", full=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        old = baseline["workflow"](alignment, **options)
        new = toytree.infer.infer_distance_tree(alignment, **options)
    assert old["tree"].get_topology_id() == new["tree"].get_topology_id()
    np.testing.assert_allclose(
        old["tree"].get_node_data("dist"), new["tree"].get_node_data("dist"), atol=1e-12
    )
    for key in ["observed", "fitted", "residuals"]:
        pd.testing.assert_frame_equal(old["diagnostics"][key], new["diagnostics"][key])
    assert old["warnings"] == new["warnings"]
    pd.testing.assert_frame_equal(
        old["bootstrap"]["replicates"], new["bootstrap"]["replicates"]
    )


@pytest.mark.parametrize("method", ["nj", "bionj"])
def test_reference_frame_ownership(baseline, method):
    """The historical adapter retains scale and frame ownership on modern NumPy."""
    expected = pd.DataFrame(
        [[0.0, 2.0, 4.0], [2.0, 0.0, 4.0], [4.0, 4.0, 0.0]],
        index=list("abc"),
        columns=list("abc"),
    )
    frame = expected.copy(deep=True)
    tree = baseline[method](frame)
    pd.testing.assert_frame_equal(frame, expected)
    pd.testing.assert_frame_equal(
        tree.distance.get_tip_distance_matrix(df=True), expected
    )


def test_fit_without_reports(monkeypatch):
    """The tree-only path retains the fit without constructing report tables."""
    import toytree.infer.src.distance.distance_fit as module

    tree = toytree.tree("((a:1,b:2):3,(c:2,d:1):2);")
    matrix = tree.distance.get_tip_distance_matrix(df=True)
    expected = module.fit_distance_tree(tree, matrix, full=True)["tree"]

    def unwanted(*args, **kwargs):
        raise AssertionError("Diagnostic reports were constructed")

    monkeypatch.setattr(module, "distance_tree_diagnostics", unwanted)
    actual = module.fit_distance_tree(tree, matrix)
    np.testing.assert_array_equal(
        actual.get_node_data("dist"), expected.get_node_data("dist")
    )


def test_polytomy_diagnostics_reference(baseline):
    """Batching a broad polytomy preserves every signed pairwise path."""
    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(200)) + ");")
    matrix = tree.distance.get_tip_distance_matrix(df=True)
    for node in tree[:-1:3]:
        node._dist = -0.5
    old = baseline["diagnostics"](tree, matrix)
    new = toytree.infer.distance_tree_diagnostics(tree, matrix)
    for key in ["observed", "fitted", "residuals"]:
        pd.testing.assert_frame_equal(old[key], new[key])
