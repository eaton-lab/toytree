"""Discrete simulations retain complete state order under normalized metadata."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("family", ["ctmc", "hidden", "correlated", "threshold"])
def test_simulators_emit_only_normalized_state_metadata(family):
    """Absent and nonalphabetical labels survive each simulator's pandas output."""
    tree = toytree.tree("(a:.2,b:.4,c:.8);")
    labels = ("zebra", "ant")
    if family == "ctmc":
        result = tree.pcm.simulate_discrete_trait(
            2, state_labels=labels, rate_scalar=0, root_prior=[1, 0], seed=19
        )
    elif family == "hidden":
        result = tree.pcm.simulate_discrete_hidden_trait(
            2,
            params={
                "observed_rates": np.zeros((2, 2, 2)),
                "hidden_rates": np.zeros((2, 2)),
            },
            state_labels=labels,
            seed=19,
        )
    elif family == "correlated":
        labels = {"X1": labels, "X2": (7, 3)}
        result = tree.pcm.simulate_discrete_correlated_trait(
            params=np.zeros((4, 4)), state_labels=labels, seed=19
        )
    else:
        result = tree.pcm.simulate_discrete_threshold_trait(
            [0], state_labels=labels, sigma2=0, seed=19
        )
    assert result.attrs["state_labels"] == labels
    assert "state_names" not in result.attrs


@pytest.mark.parametrize("family", ["hidden", "correlated"])
def test_ctmc_metadata_preserves_order_through_fit_and_asr(family):
    """Carried state labels agree with explicitly ordered parameters."""
    tree = toytree.tree("((a:.2,b:.3):.4,c:.5);")
    labels = ("zebra", "ant")
    if family == "hidden":
        data = tree.pcm.simulate_discrete_hidden_trait(
            2,
            params={
                "observed_rates": np.array(
                    [[[0, 0.2], [0.4, 0]], [[0, 1.2], [0.7, 0]]]
                ),
                "hidden_rates": np.array([[0, 0.3], [0.1, 0]]),
            },
            model="ARD",
            hidden_model="ARD",
            state_labels=labels,
            tips_only=True,
            seed=19,
        )
        rates = data.attrs["qmatrix"].copy()
        data = data.X.copy()
        fit_method = tree.pcm.fit_discrete_hidden_ctmc
        asr_method = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc
        args = (data, 2)
        kwargs = dict(model="ARD", hidden_model="ARD", fixed_rates=rates)
    else:
        labels = {"X1": labels, "X2": (7, 3)}
        rates = np.array(
            [[0, 0.2, 0.4, 0], [0.5, 0, 0, 0.8], [0.7, 0, 0, 0.9], [0, 0.3, 0.6, 0]]
        )
        data = tree.pcm.simulate_discrete_correlated_trait(
            params=rates, state_labels=labels, tips_only=True, seed=19
        )
        fit_method = tree.pcm.fit_discrete_correlated_ctmc
        asr_method = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc
        args, kwargs = (data,), dict(fixed_rates=rates)

    # Recreate persisted metadata without relying on simulator bookkeeping.
    data.attrs = {"state_labels": labels}
    fit = fit_method(*args, **kwargs)
    explicit = fit_method(*args, state_labels=labels, **kwargs)
    assert fit.state_labels == labels
    assert fit.log_likelihood == pytest.approx(explicit.log_likelihood)
    np.testing.assert_array_equal(fit.qmatrix, explicit.qmatrix)
    result = asr_method(*args, state_labels=labels, model_fit=fit)
    assert result["data"].attrs["state_labels"] == labels
    assert "state_names" not in result["data"].attrs
