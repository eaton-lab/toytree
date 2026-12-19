"""Independent state-order checks across data, generators, and posteriors."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
enumerate_ctmc = load_snapshot('validation.pcm_inference.references').enumerate_ctmc


@pytest.fixture
def example():
    """Return empirical states and an asymmetric labeled generator."""
    tree = toytree.tree("((a:0.4,b:0.6):0.3,c:0.8);")
    data = pd.Series(["wet", "dry", "wet"], index=["a", "b", "c"], name="X")
    labels = ["wet", "dry"]
    rates = pd.DataFrame([[-0.3, 0.3], [0.7, -0.7]], index=labels, columns=labels)
    prior = pd.Series([0.8, 0.2], index=labels)
    return tree, data, rates, prior


def test_real_data_infers_sorted_states_without_order_argument(example):
    """Empirical input row order does not determine the inferred state order."""
    tree, data, _, _ = example
    first = tree.pcm.fit_discrete_ctmc(data, 2, "ER")
    second = tree.pcm.fit_discrete_ctmc(data.iloc[::-1], 2, "ER")
    assert first.state_labels == ("dry", "wet")
    pd.testing.assert_frame_equal(first.qmatrix, second.qmatrix)


def test_labeled_parameters_align_and_match_enumerated_reference(example):
    """Labeled inputs reproduce enumerated likelihoods and posteriors."""
    tree, data, rates, prior = example
    result = tree.pcm.infer_ancestral_states_discrete_ctmc(
        data.iloc[::-1],
        2,
        "ARD",
        fixed_rates=rates.loc[:, ["dry", "wet"]],
        root_prior=prior.iloc[::-1],
        inplace=True,
    )
    fit = result["model_fit"]
    np.testing.assert_allclose(fit.qmatrix, rates)
    assert fit.qmatrix.loc["wet", "dry"] == pytest.approx(0.3)
    assert fit.state_labels == ("wet", "dry")
    ll, posterior = enumerate_ctmc(
        tree, rates.to_numpy(), prior.to_numpy(), {0: 0, 1: 1, 2: 0}
    )
    assert fit.log_likelihood == pytest.approx(ll)
    values = np.asarray(result["data"].X_anc_posterior.to_list())
    np.testing.assert_allclose(values, posterior, atol=1e-12)
    assert tree.feature_metadata["X_anc_posterior"]["state_labels"] == fit.state_labels
    restored = toytree.tree("((a:0.4,b:0.6):0.3,c:0.8);").set_node_data_from_dataframe(
        result["data"], query_column="index"
    )
    assert restored.feature_metadata == tree.feature_metadata


def test_explicit_permutation_changes_order_not_state_meaning(example):
    """An explicit permutation preserves rates and probabilities for each state."""
    tree, data, rates, prior = example
    first = tree.pcm.infer_ancestral_states_discrete_ctmc(
        data, 2, "ARD", fixed_rates=rates, root_prior=prior
    )
    other = tree.pcm.infer_ancestral_states_discrete_ctmc(
        data, 2, "ARD", fixed_rates=rates, root_prior=prior, state_labels=["dry", "wet"]
    )
    assert first["model_fit"].log_likelihood == pytest.approx(
        other["model_fit"].log_likelihood
    )
    np.testing.assert_allclose(
        other["model_fit"].qmatrix.loc[rates.index, rates.columns], rates
    )
    np.testing.assert_allclose(
        np.asarray(other["data"].X_anc_posterior.to_list())[:, ::-1],
        np.asarray(first["data"].X_anc_posterior.to_list()),
    )


@pytest.mark.parametrize("parameter", ["rates", "prior"])
def test_positional_parameter_requires_declared_order(example, parameter):
    """Raw parameters require a declared state order."""
    tree, data, rates, prior = example
    kwargs = (
        {"fixed_rates": rates.to_numpy()}
        if parameter == "rates"
        else {"root_prior": prior.to_numpy()}
    )
    with pytest.raises(ToytreeError, match="Positional"):
        tree.pcm.fit_discrete_ctmc(data, 2, "ARD", **kwargs)
    tree.pcm.fit_discrete_ctmc(data, 2, "ARD", state_labels=["wet", "dry"], **kwargs)


def test_unobserved_states_are_never_invented(example):
    """Unobserved states require declared identities."""
    tree, _, _, _ = example
    data = pd.Series([1, 3, 1], index=["a", "b", "c"])
    with pytest.raises(ToytreeError, match="unobserved"):
        tree.pcm.fit_discrete_ctmc(data, 4, "ER")
    data = data.astype(pd.CategoricalDtype(categories=[3, 1, 7, 9]))
    fit = tree.pcm.fit_discrete_ctmc(data, 4, "ER")
    assert fit.state_labels == (3, 1, 7, 9)


def test_metadata_survives_simulation_to_tree_and_back():
    """Simulation output and stored features retain the same complete state order."""
    tree = toytree.rtree.unittree(12, seed=7)
    data = tree.pcm.simulate_discrete_trait(
        3, state_labels=["zebra", "ant", "moose"], name="X", inplace=True, seed=8
    )
    for source in [data, "X", tree.get_tip_data("X")]:
        fit = tree.pcm.fit_discrete_ctmc(source, 3, "ER")
        assert fit.state_labels == ("zebra", "ant", "moose")


@pytest.mark.parametrize(
    "change", ["duplicate_rows", "wrong_columns", "wrong_prior", "wrong_metadata"]
)
def test_conflicting_declarations_raise(example, change):
    """Reject duplicate axes and disagreements between complete state declarations."""
    tree, data, rates, prior = example
    if change == "duplicate_rows":
        rates.index = ["wet", "wet"]
    if change == "wrong_columns":
        rates.columns = ["wet", "other"]
    if change == "wrong_prior":
        prior.index = ["wet", "other"]
    if change == "wrong_metadata":
        data.attrs["metadata"] = {"state_labels": ("wet", "other")}
    with pytest.raises(ToytreeError):
        tree.pcm.fit_discrete_ctmc(data, 2, "ARD", fixed_rates=rates, root_prior=prior)


def test_mutated_q_labels_rejected_on_mapping_reuse(example):
    """Reject relabeled Q axes when reusing a fitted generator."""
    tree, data, rates, prior = example
    fit = tree.pcm.fit_discrete_ctmc(
        data, 2, "ARD", fixed_rates=rates, root_prior=prior
    )
    fit.qmatrix.columns = ["dry", "wet"]
    with pytest.raises(ToytreeError, match="order must match"):
        tree.pcm.simulate_stochastic_map(data, fit, seed=12)


def test_automatic_pie_and_trait_legends_share_all_declared_colors(example):
    """Observed and posterior markers share colors, including absent states."""
    tree, data, _, _ = example
    labels = ("wet", "dry", "unobserved")
    tree = tree.set_node_data("X", data, metadata={"state_labels": labels})
    tree = tree.set_node_data(
        "p",
        default=(0.2, 0.8, 0.0),
        metadata={"state_labels": labels, "type": "probabilities"},
    )
    canvas, axes, _ = tree.draw()
    traits = tree.annotate.add_tip_markers(axes, color=("X", "Set2"))
    pies = tree.annotate.add_node_pie_markers(axes, "p", colors="Set2", mask=False)
    assert tuple(pies._color_mapping["categories"]) == labels
    assert tuple(traits._color_mapping["categories"]) == labels
    np.testing.assert_array_equal(
        pies._color_mapping["colors"], traits._color_mapping["category_colors"]
    )
    tree.annotate.add_legend_from_annotation_marker(axes, pies)
    tree.annotate.add_legend_from_annotation_marker(axes, traits)


@pytest.mark.parametrize(
    "values", [[0, True, 1], [False, 0, 1], [{"a": 1}, 0, 1], [(0, 1), 0, 1]]
)
def test_every_observation_is_validated_before_deduplication(example, values):
    """Boolean equality and unhashable values cannot bypass state validation."""
    tree, _, _, _ = example
    data = pd.Series(values, index=["a", "b", "c"], dtype=object)
    with pytest.raises(ToytreeError, match="observed states"):
        tree.pcm.fit_discrete_ctmc(data, 2, "ER")


def test_fitter_reads_simulator_series_order(example):
    """Preserve the declared state order in scalar simulator Series metadata."""
    tree, data, rates, prior = example
    data.attrs["state_labels"] = ("wet", "dry")
    fit = tree.pcm.fit_discrete_ctmc(
        data,
        2,
        "ARD",
        fixed_rates=rates.to_numpy(),
        root_prior=prior.to_numpy(),
    )
    assert fit.state_labels == ("wet", "dry")
    np.testing.assert_allclose(fit.qmatrix, rates)
