"""Score ownership, identity, and atomic rooting regression tests."""

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError


def fixture():
    """Fixture."""
    return toytree.tree("((a:1,b:2):3,c:4,d:5);")


def call(tree, method, **kwargs):
    """Call."""
    if method == "MAD":
        return tree.mod.root_on_minimal_ancestor_deviation(**kwargs)
    return tree.mod.root_on_minimal_dlc(toytree.tree("((a,b),(c,d));"), **kwargs)


def snapshot(tree):
    """Snapshot."""
    return tree.write(
        features=set(tree.features) - {"idx", "height"}, include_metadata=True
    )


@pytest.mark.parametrize("method", ["MAD", "DLC"])
@pytest.mark.parametrize("metadata_only", [False, True])
def test_collision_rejects_before_scoring_and_is_atomic(
    method, metadata_only, monkeypatch
):
    """Collision rejects before scoring and is atomic."""
    tree = fixture()
    tree = tree.set_node_data(
        method, {0: (2**80, "001", None)}, metadata={"notes": {"user": "retained"}}
    )
    if metadata_only:
        for node in tree:
            if hasattr(node, method):
                delattr(node, method)
    before = snapshot(tree)
    import toytree.mod._src.root_funcs as funcs

    def fail(*args, **kwargs):
        pytest.fail("candidate enumeration started before collision validation")

    monkeypatch.setattr(funcs.itertools, "combinations", fail)
    monkeypatch.setattr(funcs, "reconcile_gene_tree_dlc", fail)
    with pytest.raises(ToytreeError, match="collisions"):
        call(tree, method, store_scores=True, inplace=True)
    assert snapshot(tree) == before


@pytest.mark.parametrize("method", ["MAD", "DLC"])
def test_no_storage_preserves_user_values_and_metadata(method):
    """No storage preserves user values and metadata."""
    tree = fixture().set_node_data(
        method, {0: (2**80, "001", None)}, metadata={"notes": {"user": "retained"}}
    )
    result = call(tree, method, store_scores=False)
    assert result.get_nodes("a")[0].__dict__[method] == (2**80, "001", None)
    assert result.feature_metadata[method] == tree.feature_metadata[method]
    assert method + "_root_prob" not in result.features
    assert method not in result.edge_features
    assert snapshot(toytree.tree(snapshot(result))) == snapshot(result)


@pytest.mark.parametrize("method", ["MAD", "DLC"])
def test_prefix_overwrite_and_score_metadata(method):
    """Prefix overwrite and score metadata."""
    tree = fixture().set_node_data(method, {0: "user"})
    result = call(tree, method, store_scores=True, prefix="run")
    assert getattr(result.get_nodes("a")[0], method) == "user"
    for name in ("run_" + method, "run_" + method + "_root_prob"):
        assert name in result.edge_features
        assert result.feature_metadata[name]["notes"]["method"] == method
    with pytest.raises(ToytreeError, match="collisions"):
        call(result, method, store_scores=True, prefix="run")
    repeated = call(
        result, method, store_scores=True, prefix="run", overwrite_features=True
    )
    assert repeated.feature_metadata == result.feature_metadata
    restored = toytree.tree(snapshot(repeated))
    assert restored.feature_metadata == repeated.feature_metadata
    expected = call(fixture(), method, store_scores=True)
    replacement = call(tree, method, store_scores=True, overwrite_features=True)
    assert replacement.feature_metadata[method] == expected.feature_metadata[method]
    assert [getattr(n, method, None) for n in replacement[:-1]] == [
        getattr(n, method, None) for n in expected[:-1]
    ]


@pytest.mark.parametrize("method", ["MAD", "DLC"])
@pytest.mark.parametrize(
    "kwargs",
    [
        {"prefix": ""},
        {"prefix": "_bad"},
        {"prefix": "a-b"},
        {"store_scores": 1},
        {"return_stats": 1},
        {"inplace": "yes"},
        {"overwrite_features": 1},
        {"store_scores": False, "prefix": "run"},
        {"store_scores": False, "overwrite_features": True},
    ],
)
def test_invalid_controls(method, kwargs):
    """Invalid controls."""
    with pytest.raises(ToytreeError):
        call(fixture(), method, **kwargs)


def test_duplicate_names_restricted_mad_uses_node_identity():
    """Duplicate names restricted mad uses node identity."""
    unique = fixture()
    duplicate = fixture()
    duplicate[2].name = "a"
    expected = unique.mod.root_on_minimal_ancestor_deviation(unique[0])
    observed = duplicate.mod.root_on_minimal_ancestor_deviation(duplicate[0])
    assert [n.dist for n in observed] == pytest.approx([n.dist for n in expected])
    assert [n.MAD for n in observed[:-1]] == pytest.approx(
        [n.MAD for n in expected[:-1]]
    )


def test_explicit_null_moves_as_edge_data_without_filling_absence():
    """Explicit null moves as edge data without filling absence."""
    tree = fixture()
    tree[4].tag = None
    tree.edge_features |= {"tag"}
    result = tree.root("a")
    assert sum(hasattr(n, "tag") for n in result) == 1
    assert next(n.tag for n in result if hasattr(n, "tag")) is None
    assert sum(hasattr(n, "tag") for n in toytree.tree(snapshot(result))) == 1


@pytest.mark.parametrize("method", ["root", "unroot"])
def test_extreme_basal_overflow_atomic(method):
    """Extreme basal overflow atomic."""
    tree = toytree.tree("((a:1,b:2):1e308,(c:3,d:4):1e308);")
    before = snapshot(tree)
    with pytest.raises(ToytreeError):
        getattr(tree, method)(*(["a"] if method == "root" else []), inplace=True)
    assert snapshot(tree) == before


@pytest.mark.parametrize("method", ["root", "unroot", "root_on_midpoint"])
def test_boolean_controls_and_failed_refresh_atomic(method, monkeypatch):
    """Boolean controls and failed refresh atomic."""
    tree = fixture()
    if method == "unroot":
        tree = tree.root("a")
    args = ["a"] if method == "root" else []
    with pytest.raises(ToytreeError, match="Boolean"):
        getattr(tree.mod, method)(*args, inplace=1)
    before = snapshot(tree)

    def fail(self):
        raise ToytreeError("injected update failure")

    monkeypatch.setattr(toytree.ToyTree, "_update", fail)
    with pytest.raises(ToytreeError):
        getattr(tree.mod, method)(*args, inplace=True)
    monkeypatch.undo()
    assert snapshot(tree) == before


@pytest.mark.parametrize(
    "weight", [True, np.bool_(False), -1, float("nan"), float("inf"), [1]]
)
def test_dlc_weights_before_search(weight):
    """Dlc weights before search."""
    with pytest.raises(ToytreeError):
        call(fixture(), "DLC", weight_duplications=weight)


def test_scaled_clock_cv_extreme_values():
    """Scaled clock cv extreme values."""
    from toytree.mod._src._rooting_validation import clock_cv

    for ddof in [0, 1]:
        assert clock_cv([1e307, 2e307, 3e307], ddof) == pytest.approx(
            clock_cv([1, 2, 3], ddof)
        )


@pytest.mark.parametrize("value", [None, float("nan"), (2**80, "001")])
def test_unroot_preserves_explicit_missing_basal_annotation(value):
    """Unrooting must distinguish a stored missing value from absence."""
    tree = toytree.tree("((a:1,b:2):3,(c:4,d:5):6);")
    tree.treenode.children[0].tag = value
    tree.edge_features |= {"tag"}
    result = tree.unroot()
    stored = [n for n in result if hasattr(n, "tag")]
    assert len(stored) == 1
    recovered = toytree.tree(snapshot(result))
    assert sum(hasattr(n, "tag") for n in recovered) == 1
    observed = next(n.tag for n in recovered if hasattr(n, "tag"))
    if isinstance(value, float):
        assert np.isnan(observed)
    else:
        assert observed == value


@pytest.mark.parametrize("method", ["MAD", "DLC"])
def test_numpy_booleans_and_probability_metadata(method):
    """Accept NumPy controls and retain ordered scientific feature metadata."""
    tree = fixture().set_node_data(
        "states",
        {node.idx: (0.25, 0.75) for node in fixture()},
        metadata={
            "association": "edge",
            "type": "probabilities",
            "state_labels": (2, 1),
        },
    )
    result = call(
        tree,
        method,
        inplace=np.bool_(False),
        store_scores=np.bool_(True),
        return_stats=np.bool_(False),
        overwrite_features=np.bool_(False),
    )
    restored = toytree.tree(snapshot(result))
    assert restored.feature_metadata["states"] == tree.feature_metadata["states"]
    assert tuple(restored.feature_metadata["states"]["state_labels"]) == (2, 1)
    assert all(n.states == (0.25, 0.75) for n in restored if hasattr(n, "states"))


@pytest.mark.parametrize("phase", ["refresh", "commit_state"])
def test_late_preparation_failure_leaves_original_nodes_and_metadata(
    monkeypatch, phase
):
    """Failures after completed work-tree edits never publish nodes or metadata."""
    from toytree.mod._src import _validation

    tree = fixture().set_node_data(
        "state",
        {"a": "x"},
        metadata={"type": "categorical", "state_labels": ["x", "y"]},
    )
    before = snapshot(tree)
    nodes = tuple(tree)
    owner = toytree.ToyTree if phase == "refresh" else _validation
    name = "_update" if phase == "refresh" else "prepare_tree_state"
    original = getattr(owner, name)
    calls = []

    def fail_after_preparation(work):
        calls.append(work)
        original(work)
        assert work is not tree
        assert work.is_rooted() and not tree.is_rooted()
        raise ToytreeError("late preparation failure")

    with monkeypatch.context() as patch:
        patch.setattr(owner, name, fail_after_preparation)
        with pytest.raises(ToytreeError, match="late preparation"):
            tree.root("a", inplace=True)
    assert len(calls) == 1
    assert tuple(tree) == nodes
    assert snapshot(tree) == before
