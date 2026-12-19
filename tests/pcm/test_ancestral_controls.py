"""Strict controls must fail before inference or mutation in public APIs."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize(
    "api,kwargs,control",
    [
        (
            "infer_ancestral_states_discrete_ctmc",
            {"data": "X", "nstates": 2, "model": "ER"},
            "inplace",
        ),
        ("infer_ancestral_states_continuous_ml", {"data": "X"}, "inplace"),
        ("get_ancestral_states_pic", {"trait": "X"}, "inplace"),
        (
            "infer_node_states_pgls",
            {"formula": "X ~ 1"},
            "use_internal_node_predictors",
        ),
        ("infer_node_states_pgls", {"formula": "X ~ 1"}, "warn_on_missing_predictors"),
    ],
)
@pytest.mark.parametrize("value", ["no", 0, 1, None])
def test_boolean_controls_are_strict_before_data_access(api, kwargs, control, value):
    """Boolean controls are strict before data access."""
    tree = toytree.rtree.unittree(6, seed=4)
    before = tree.write(include_metadata=True)
    with pytest.raises(toytree.utils.ToytreeError, match=control):
        getattr(tree.pcm, api)(**kwargs, **{control: value})
    assert tree.write(include_metadata=True) == before


@pytest.mark.parametrize(
    "api", ["get_phylogenetic_independent_contrasts", "get_ancestral_states_pic"]
)
@pytest.mark.parametrize("epsilon", [float("nan"), float("inf"), True, 0, -1])
def test_pic_epsilon_fails_before_missing_data(api, epsilon):
    """Pic epsilon fails before missing data."""
    tree = toytree.tree("(a,b);")
    with pytest.raises(toytree.utils.ToytreeError, match="epsilon"):
        getattr(tree.pcm, api)("missing", epsilon=epsilon)


def test_numpy_booleans_retain_public_semantics():
    """Numpy booleans retain public semantics."""
    tree = toytree.rtree.unittree(6, seed=4).set_node_data(
        "X", dict(enumerate([0.2, 1.5, -0.8, 3.1, 1.8, -0.3]))
    )
    tree.pcm.infer_ancestral_states_continuous_ml("X", inplace=np.bool_(False))
    assert "X_anc" not in tree.features
    tree.pcm.get_ancestral_states_pic("X", inplace=np.bool_(True))
    assert "X_anc" in tree.features
