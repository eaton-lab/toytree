"""Tree normalization must not compute likelihood messages that are discarded."""

# ruff: noqa: F811
import numpy as np
import pytest
from test_sequence_joint_search import example  # noqa: F401

from toytree.infer.src.search import sequence_joint_search as joint
from toytree.infer.src.search import sequence_search as fixed
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.utils import ToytreeError


@pytest.mark.parametrize("rooted", [False, True])
@pytest.mark.parametrize("method", ["fixed", "joint"])
def test_no_discarded_cache(example, monkeypatch, rooted, method):
    """Normalize identically, retaining tip ownership and resetting internal data."""
    tree, aln, model = example
    if rooted:
        tree = tree.root("a")
    tree[0].custom = {"node": tree[1], "values": [1]}
    tree.treenode.name = "old_root"
    tree.treenode._dist = 0.7
    before = tree.write()
    unrooted = tree.unroot()
    expected = EdgeLikelihoodCache(unrooted, aln, model).materialize()
    state = NNIState(unrooted).materialize()
    assert expected.write() == state.write()
    assert [(n.idx, n.name) for n in expected] == [(n.idx, n.name) for n in state]

    def forbidden(*args, **kwargs):
        raise AssertionError("normalization constructed an unused likelihood cache")

    monkeypatch.setattr(EdgeLikelihoodCache, "__init__", forbidden)
    with pytest.warns(RuntimeWarning):
        if method == "joint":
            result = joint.search_sequence_tree_joint(
                tree,
                aln,
                model=model,
                fit_parameters=("kappa",),
                max_cycles=0,
                full=True,
            )
        else:
            result = fixed.search_sequence_tree(
                tree, aln, model=model, max_rounds=0, full=True
            )
    assert result["tree"].get_topology_id() == expected.get_topology_id()
    assert tree.write() == before
    out = result["tree"]
    tip = out.get_nodes(tree[0].name)[0]
    assert tip.custom["node"] is out.get_nodes(tree[1].name)[0]
    assert tip.custom["values"] is not tree[0].custom["values"]
    assert all(n.name == "" for n in out if not n.is_leaf())
    assert out.treenode.dist == 0
    assert np.isfinite(result["log_likelihood"])


@pytest.mark.parametrize("method", ["fixed", "joint"])
@pytest.mark.parametrize(
    "setting,value", [("TOYTREE_NNI_BACKEND", "bad"), ("TOYTREE_NNI_STRATEGY", "bad")]
)
def test_backend_errors_before_fit(example, monkeypatch, method, setting, value):
    """Removing the cache must not defer backend errors until after fitting."""
    tree, aln, model = example
    monkeypatch.setenv(setting, value)
    module = fixed if method == "fixed" else joint

    def forbidden(*args, **kwargs):
        raise AssertionError("invalid backend reached numerical fitting")

    monkeypatch.setattr(module, "fit_sequence_tree", forbidden)
    function = (
        module.search_sequence_tree
        if method == "fixed"
        else module.search_sequence_tree_joint
    )
    with pytest.raises(ToytreeError, match="TOYTREE_NNI"):
        function(tree, aln, model=model)
