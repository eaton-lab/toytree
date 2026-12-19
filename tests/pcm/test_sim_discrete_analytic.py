"""Independent distribution checks through the public discrete simulation API."""

import numpy as np
import pandas as pd
import pytest

import toytree
from validation.pcm_simulation.run_discrete_analytic import (
    BASE_SEED,
    CASES,
    check_case,
    transition_law,
)


@pytest.mark.parametrize("name", CASES)
def test_public_simulation_matches_independent_tree_distribution(name):
    """Joint node states and their marginals follow independently derived laws."""
    stream = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))[
        list(CASES).index(name)
    ]
    result = check_case(name, nreplicates=4000, seed=int(stream.generate_state(1)[0]))
    assert result["passed"], result


@pytest.mark.parametrize("name", CASES)
def test_closed_form_references_obey_transition_laws(name):
    """Verify the analytic targets' boundary, normalization, and composition."""
    case = CASES[name]
    nstates = len(case["root_prior"])
    np.testing.assert_allclose(transition_law(case, 0), np.eye(nstates), atol=1e-15)
    first = transition_law(case, 0.3)
    second = transition_law(case, 0.8)
    assert np.all(first >= 0)
    np.testing.assert_allclose(first.sum(axis=1), 1, atol=1e-15)
    np.testing.assert_allclose(first @ second, transition_law(case, 1.1), atol=1e-15)

    # The derivative at zero must recover the entered direct rates. This guards
    # against a consistently mis-scaled oracle that still obeys composition.
    entered = np.asarray(case["relative_rates"], dtype=float)
    qmatrix = (
        np.full((nstates, nstates), entered) if entered.ndim == 0 else entered.copy()
    )
    qmatrix *= case["rate_scalar"]
    np.fill_diagonal(qmatrix, 0)
    np.fill_diagonal(qmatrix, -qmatrix.sum(axis=1))
    step = 1e-5
    derivative = (
        -3 * np.eye(nstates)
        + 4 * transition_law(case, step)
        - transition_law(case, 2 * step)
    ) / (2 * step)
    np.testing.assert_allclose(derivative, qmatrix, atol=5e-9, rtol=0)


def test_public_simulation_respects_branch_unit_conversion():
    """Reciprocal changes to rate and branch units preserve complete draws."""
    original = toytree.tree("((a:0.2,b:0.7):0.35,c:1.1);")
    converted = original.set_node_data(
        "dist", {node.idx: node.dist * 1000 for node in original}
    )
    settings = dict(
        nstates=3,
        model="ARD",
        relative_rates=[[0, 2, 0.4], [0.1, 0, 0.6], [0.3, 1.1, 0]],
        root_prior=[0.5, 0.3, 0.2],
        state_labels=["zebra", "ant", "moose"],
    )
    for seed in range(20):
        first = original.pcm.simulate_discrete_trait(
            **settings, rate_scalar=0.7, seed=seed
        )
        second = converted.pcm.simulate_discrete_trait(
            **settings, rate_scalar=0.0007, seed=seed
        )
        pd.testing.assert_series_equal(first, second)


@pytest.mark.parametrize("model", ["ER", "SYM", "ARD"])
def test_zero_rates_preserve_every_sampled_root(model):
    """At zero overall rate every branch inherits its root, including polytomies."""
    tree = toytree.tree("((a:0,b:0.7):0.35,c:2.1,d:100);")
    rng = np.random.default_rng(73)
    for _ in range(30):
        values = tree.pcm.simulate_discrete_trait(
            3, model=model, rate_scalar=0, root_prior=[0.5, 0.3, 0.2], seed=rng
        )
        assert values.nunique() == 1
