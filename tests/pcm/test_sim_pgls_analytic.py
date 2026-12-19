"""Independent joint-law validation of public PGLS response simulation."""

import numpy as np
import pandas as pd
import pytest

import toytree
from validation.pcm_simulation.run_pgls_analytic import (
    BASE_SEED,
    CASES,
    check_case,
    inputs,
    reference,
    sample_case,
    score_case,
)


@pytest.mark.parametrize("name", CASES)
def test_complete_public_pgls_distribution(name):
    """Check the complete joint response law with predeclared simultaneous bounds."""
    stream = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))[
        list(CASES).index(name)
    ]
    result = check_case(name, 3000, int(stream.generate_state(1)[0]))
    assert result["passed"], result


def test_reference_matches_hand_written_nonultrametric_covariance():
    """Anchor shared-path assembly to a covariance matrix calculated by hand."""
    labels, mean, covariance = reference("nonultrametric")
    assert labels == ["a", "b", "c"]
    np.testing.assert_allclose(
        covariance,
        0.7 / 1.1 * np.array([[0.55, 0.35, 0], [0.35, 1.05, 0], [0, 0, 1.1]]),
        atol=1e-14,
    )
    np.testing.assert_allclose(mean, 0.5 + 1.2 * np.array([-0.8, 0.15, 1.1]))


@pytest.mark.parametrize(
    "name", ["balanced_partial", "nonultrametric", "categorical_filtered"]
)
def test_branch_unit_rescaling_preserves_seeded_response(name):
    """Uniform time-unit conversion leaves the normalized response unchanged."""
    tree, data, kwargs = inputs(name)
    rescaled = tree.set_node_data("dist", {node.idx: node.dist * 1000 for node in tree})
    original = tree.pcm.simulate_pgls_trait(**kwargs, data=data, seed=12)
    converted = rescaled.pcm.simulate_pgls_trait(**kwargs, data=data, seed=12)
    np.testing.assert_allclose(original, converted, atol=1e-14, rtol=0)


def test_zero_terminal_edge_preserves_fixed_root_exactly():
    """A tip joined directly to the root by a zero edge has no residual noise."""
    tree = toytree.tree("(a:0,b:1,c:2)root;")
    for seed in range(10):
        result = tree.pcm.simulate_pgls_trait("y ~ 1", {"Intercept": 0.5}, seed=seed)
        assert result.loc["a"] == 0.5


def test_zero_sister_edges_share_residual_exactly():
    """Zero sister branches copy the same realized ancestral residual."""
    tree = toytree.tree("((a:0,b:0)ancestor:1,c:2)root;")
    for seed in range(10):
        result = tree.pcm.simulate_pgls_trait("y ~ 1", {"Intercept": 0.5}, seed=seed)
        assert result.loc["a"] == result.loc["b"]


def test_labeled_order_and_formula_filtering_do_not_change_draw():
    """Tip names determine alignment even with reversed tables and missing rows."""
    tree, data, kwargs = inputs("categorical_filtered")
    first = tree.pcm.simulate_pgls_trait(**kwargs, data=data, seed=7)
    second = tree.pcm.simulate_pgls_trait(**kwargs, data=data.iloc[::-1], seed=7)
    pd.testing.assert_series_equal(first, second)
    assert list(first.index) == ["a", "c", "d"]


@pytest.mark.parametrize("defect", ["mean", "variance", "dependence"])
def test_validation_detects_wrong_joint_law(defect):
    """Reject perturbed means, variances, and dependence with intact marginals."""
    name = "balanced_partial"
    samples = sample_case(name, 3000, BASE_SEED)
    assert score_case(name, samples)["passed"]
    _, mean, _ = reference(name)
    if defect == "mean":
        samples += 0.7
    elif defect == "variance":
        samples = mean + 1.8 * (samples - mean)
    else:
        # Preserve each marginal distribution while breaking sister dependence.
        samples[:, 0] = samples[::-1, 0]
    assert not score_case(name, samples)["passed"]
