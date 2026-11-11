"""Composition and support invariants for the sequence workflow."""

from functools import wraps

import numpy as np
import pytest

import toytree
from toytree.infer.src.trees._split_support import map_split_support
from toytree.utils import ToytreeError


@pytest.fixture
def alignment():
    """Verify alignment behavior."""
    tree = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
    return tree.pcm.simulate_sequence_alignment(
        nsites=800, seed=21, return_type="alignment"
    )


@pytest.mark.parametrize("method", ["nj", "bionj"])
@pytest.mark.parametrize("distance_method", ["correction", "likelihood"])
@pytest.mark.parametrize("lengths", ["joining", "distance", "likelihood"])
def test_explicit_stages(alignment, method, distance_method, lengths):
    """Verify test explicit stages behavior."""
    model = toytree.infer.NucleotideModel()
    kwargs = {"model": model} if lengths == "likelihood" else {}
    result = toytree.infer.infer_distance_tree(
        alignment,
        method=method,
        distance_method=distance_method,
        branch_lengths=lengths,
        full=True,
        **kwargs,
    )
    distance = (
        toytree.infer.sequence_distance_matrix
        if distance_method == "correction"
        else toytree.infer.sequence_distance_matrix_ml
    )
    matrix = distance(alignment, model="JC69")
    join = (
        toytree.infer.matrix_to_bionj
        if method == "bionj"
        else toytree.infer.matrix_to_nj
    )
    expected = join(matrix)
    if lengths != "joining":
        expected = toytree.infer.fit_distance_tree(expected, matrix)
    if lengths == "likelihood":
        expected = toytree.infer.fit_sequence_tree(expected, alignment, model=model)
    np.testing.assert_allclose(
        result["tree"].get_node_data("dist"), expected.get_node_data("dist")
    )
    assert result["tree"].get_topology_id() == expected.get_topology_id()
    assert result["bootstrap"] is None
    if distance_method == "correction":
        assert result["settings"]["distance_kwargs"]["model"] == "JC69"
    else:
        assert result["model_estimation"]["fit"]["fitted_model"].name == "JC69"


def test_seed_and_support(alignment):
    """Verify test seed and support behavior."""
    before = alignment.to_numpy()
    args = dict(nreplicates=12, seed=7, full=True)
    result = toytree.infer.infer_distance_tree(alignment, **args)
    repeated = toytree.infer.infer_distance_tree(alignment, **args)
    plain = toytree.infer.infer_distance_tree(alignment)
    np.testing.assert_array_equal(before, alignment.to_numpy())
    np.testing.assert_allclose(
        result["tree"].get_node_data("dist"), plain.get_node_data("dist")
    )
    np.testing.assert_allclose(
        result["tree"].get_node_data("support"),
        repeated["tree"].get_node_data("support"),
    )
    # Count bipartitions independently through the public iterator.
    sets = [
        set(t.iter_bipartitions(type=frozenset)) for t in result["bootstrap"]["trees"]
    ]
    for node in result["tree"][result["tree"].ntips : -1]:
        side = frozenset(n.name for n in node.iter_leaves())
        other = frozenset(result["tree"].get_tip_labels()) - side
        count = sum(
            (side, other) in splits or (other, side) in splits for splits in sets
        )
        assert node.support == count / 12


def test_absent_duplicate_and_empty_support():
    """Verify test absent duplicate and empty support behavior."""
    target = toytree.tree("((a:1,b:1):2,(c:1,d:1):3):7;")
    target.treenode._dist = 7
    same = target.copy()
    different = toytree.tree("((a:1,c:1):1,b:1,d:1);")
    result = map_split_support(target, [same, different])
    assert all(n.support == 0.5 for n in result[4:-1])
    absent = map_split_support(target, [different])
    assert all(n.support == 0 for n in absent[4:-1])
    empty = map_split_support(target, [])
    assert all(np.isnan(n.support) for n in empty)
    assert result.treenode.dist == 7


@pytest.mark.parametrize(
    "kwargs",
    [
        {"method": "upgma"},
        {"distance_method": "other"},
        {"branch_lengths": "other"},
        {"nreplicates": True},
        {"nreplicates": -1},
        {"on_failure": "report"},
        {"distance_kwargs": {"full": True}},
        {"distance_kwargs": {"unknown": True}},
        {"distance_kwargs": {"on_invalid": "nan"}},
        {"fit_kwargs": {}},
        {"model": toytree.infer.NucleotideModel()},
        {
            "branch_lengths": "likelihood",
            "model": toytree.infer.NucleotideModel(),
            "fit_kwargs": {"full": True},
        },
    ],
)
def test_invalid_options(alignment, kwargs):
    """Verify test invalid options behavior."""
    with pytest.raises(ToytreeError):
        toytree.infer.infer_distance_tree(alignment, **kwargs)


def test_report_all_failed(alignment, monkeypatch):
    """Verify test report all failed behavior."""
    import toytree.infer.src.workflows.sequence_workflow as workflow

    monkeypatch.setattr(
        workflow,
        "bootstrap_distance_tree",
        lambda *a, **k: dict(trees=[], consensus=None, n_successful=0, n_failed=3),
    )
    result = workflow.infer_distance_tree(
        alignment, nreplicates=3, on_failure="report", full=True
    )
    assert result["bootstrap"]["consensus"] is None
    assert all(np.isnan(n.support) for n in result["tree"])


def test_invalid_distances():
    """Verify test invalid distances behavior."""
    with pytest.raises(ToytreeError):
        toytree.infer.infer_distance_tree({"a": "AAAA", "b": "CCCC", "c": "GGGG"})


@pytest.mark.parametrize("representation", ["mapping", "array", "frame"])
def test_existing_inputs(alignment, representation):
    """All legacy containers retain numerical results and independent ownership."""
    data = {
        "mapping": alignment.to_dict,
        "array": alignment.to_numpy,
        "frame": alignment.to_dataframe,
    }[representation]()
    result = toytree.infer.infer_distance_tree(data)
    expected = toytree.infer.infer_distance_tree(alignment)
    np.testing.assert_allclose(
        result.get_node_data("dist"), expected.get_node_data("dist")
    )


def test_explicit_bootstrap_settings(alignment):
    """Resolved correction options reproduce the exact component resamples."""
    options = {"model": "K80", "deletion": "complete"}
    wrapped = toytree.infer.infer_distance_tree(
        alignment, distance_kwargs=options, nreplicates=8, seed=19, full=True
    )
    direct = toytree.infer.bootstrap_distance_tree(
        alignment, distance_kwargs=options, nreplicates=8, seed=19
    )
    assert [t.write() for t in wrapped["bootstrap"]["trees"]] == [
        t.write() for t in direct["trees"]
    ]
    assert options == {"model": "K80", "deletion": "complete"}


def test_negative_joining_and_warning_capture(monkeypatch, alignment):
    """Joining preserves negative estimates while default refinement fits them."""
    import pandas as pd

    import toytree.infer.src.workflows.sequence_workflow as workflow

    matrix = pd.DataFrame(
        [[0, 1, 1, 1], [1, 0, 4, 4], [1, 4, 0, 4], [1, 4, 4, 0]],
        index=alignment.names,
        columns=alignment.names,
    )
    @wraps(workflow.sequence_distance_matrix)
    def controlled_distance(*args, **kwargs):
        return {"distances": matrix}

    monkeypatch.setattr(workflow, "sequence_distance_matrix", controlled_distance)
    with pytest.warns(UserWarning, match="joining"):
        result = workflow.infer_distance_tree(
            alignment, branch_lengths="joining", full=True
        )
    assert result["diagnostics"]["negative_edge_count"] > 0
    assert any(w["stage"] == "joining" for w in result["warnings"])
    with pytest.warns(UserWarning):
        fitted = workflow.infer_distance_tree(alignment)
    assert all(n.dist >= 0 for n in fitted)


def test_fit_failure_propagates(monkeypatch, alignment):
    """Reporting bootstrap failures does not mask primary fit failures."""
    import toytree.infer.src.workflows.sequence_workflow as workflow

    def fail(*args, **kwargs):
        raise ToytreeError("failed convergence")

    monkeypatch.setattr(workflow, "fit_distance_tree", fail)
    with pytest.raises(ToytreeError, match="failed convergence"):
        workflow.infer_distance_tree(alignment, full=True, on_failure="report")
