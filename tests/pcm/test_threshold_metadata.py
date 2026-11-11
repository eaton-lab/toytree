"""Ordered threshold metadata survives simulation, transfers and reconstruction."""

import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError

LABELS = ("high alphabetically", "absent", "low alphabetically")


def simulation(**kwargs):
    """Create a tip-only character with an absent upper category."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    frame = tree.pcm.simulate_discrete_threshold_trait(
        [0, 100],
        name="expression",
        state_labels=LABELS,
        seed=17,
        tips_only=True,
        **kwargs,
    )
    return tree, frame


def test_simulation_metadata_is_per_feature_and_includes_absent_states():
    """Preserve all ordered labels without fixing simulation truth during inference."""
    tree, frame = simulation(inplace=True)
    expected = {"state_labels": LABELS, "type": "categorical"}
    assert tree.feature_metadata["expression"] == expected
    assert frame.attrs["feature_metadata"]["expression"] == expected
    assert "expression_liability" not in tree.feature_metadata
    assert frame.attrs["feature_metadata"]["expression_liability"] == {}
    assert tree.get_node_data("expression").iloc[tree.ntips :].isna().all()
    for data in ["expression", frame.expression, frame[["expression"]]]:
        model = ThresholdTreeModel(tree, data, 3)
        assert model.labels == LABELS
        assert model.free_thresholds  # Simulation truth must not constrain inference.
        assert model.root_fixed is None
    copied = tree.copy()
    assert ThresholdTreeModel(copied, "expression", 3).labels == LABELS


def test_dataframe_and_series_transfer_metadata_and_clear_stale_liability_labels():
    """Transfer declarations and replace obsolete ones when reusing feature names."""
    tree, frame = simulation()
    tree.set_node_data(
        "expression_liability",
        default=0,
        metadata={"state_labels": (0, 1)},
        inplace=True,
    )
    tree.set_node_data_from_dataframe(frame, inplace=True)
    assert tree.feature_metadata["expression"]["state_labels"] == LABELS
    assert "expression_liability" not in tree.feature_metadata
    tree.set_node_data("transferred", frame.expression, inplace=True)
    assert tree.feature_metadata["transferred"]["state_labels"] == LABELS
    # Re-simulating a feature replaces the old state space, including the liability.
    tree.pcm.simulate_discrete_threshold_trait(
        [0], name="expression", inplace=True, seed=8
    )
    assert tree.feature_metadata["expression"]["state_labels"] == (0, 1)


def test_custom_integer_order_is_not_replaced_by_sorted_codes():
    """Interpret custom integer codes in declared liability order."""
    tree, _ = simulation()
    data = pd.Series([8, 2, None], name="expression")
    data.attrs["metadata"] = {"state_labels": (8, 5, 2)}
    model = ThresholdTreeModel(tree, data.iloc[::-1], 3)
    assert model.node_states[:3].tolist() == [0, 2, -1]
    with pytest.raises(ToytreeError, match="Conflicting.*order"):
        ThresholdTreeModel(tree, data, 3, state_labels=(2, 5, 8))
    with pytest.raises(ToytreeError):
        ThresholdTreeModel(tree, data, 2)


def test_ordered_categorical_dtype_and_conflicting_declarations():
    """Honor ordered dtypes and require an order for nominal categories."""
    tree, _ = simulation()
    data = pd.Series(
        pd.Categorical([LABELS[0], LABELS[2]], categories=LABELS, ordered=True)
    )
    assert ThresholdTreeModel(tree, data, 3).labels == LABELS
    with pytest.raises(ToytreeError, match="Conflicting.*order"):
        ThresholdTreeModel(tree, data, 3, state_labels=LABELS[::-1])
    data = data.cat.as_unordered()
    with pytest.raises(ToytreeError, match="Unordered"):
        ThresholdTreeModel(tree, data, 3)
    assert ThresholdTreeModel(tree, data, 3, state_labels=LABELS).labels == LABELS


def test_reconstruction_metadata_and_fit_reuse_conflict():
    """Carry tuple order to ancestral features and reject incompatible reuse."""
    tree, frame = simulation(inplace=True)
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        "expression",
        3,
        nchains=2,
        nsteps=80,
        burnin=20,
        seed=11,
    )
    assert fit.state_labels == LABELS
    assert not hasattr(fit, "state_names")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = tree.pcm.infer_ancestral_states_discrete_threshold(
            "expression",
            3,
            model_fit=fit,
            inplace=True,
        )
    metadata = tree.feature_metadata
    assert metadata["expression_anc_posterior"] == {
        "state_labels": LABELS,
        "type": "probabilities",
    }
    assert metadata["expression_anc"]["state_labels"] == LABELS
    assert metadata["expression_anc_mcse"]["notes"] == {
        "component_labels": list(LABELS),
    }
    for feature in result["data"]:
        returned = result["data"].attrs["feature_metadata"][feature]
        assert returned == metadata.get(feature, {})
    assert "expression_liability_mean" not in metadata
    np.testing.assert_allclose(
        np.array(result["data"].expression_anc_posterior.tolist()).sum(axis=1), 1
    )
    with pytest.raises(ToytreeError, match="categories, not probabilities"):
        ThresholdTreeModel(tree, "expression_anc_posterior", 3)
    changed = frame.expression.copy()
    changed.attrs["metadata"] = {"state_labels": LABELS[::-1]}
    with pytest.raises(ToytreeError, match="Conflicting.*order"):
        tree.pcm.infer_ancestral_states_discrete_threshold(changed, 3, model_fit=fit)
