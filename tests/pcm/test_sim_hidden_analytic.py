"""Independent end-to-end distribution checks for hidden CTMC simulation."""

import numpy as np
import pytest

import toytree
from validation.pcm_simulation.run_hidden_analytic import (
    BASE_SEED,
    CASES,
    check_case,
    enumerate_distribution,
    generator,
    root_probabilities,
    sample_case,
    score_case,
    uniformization,
)


@pytest.mark.parametrize("name", CASES)
def test_public_hidden_simulation_matches_enumerated_tree_distribution(name):
    """Check full assignments and observed/hidden node and pair projections."""
    stream = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))[
        list(CASES).index(name)
    ]
    result = check_case(name, 3000, int(stream.generate_state(1)[0]))
    assert result["passed"], result


@pytest.mark.parametrize("duration", [0, 1e-5, 0.8, 100])
def test_uniformization_matches_closed_form_binary_transition(duration):
    """Anchor the independent series to a known Kolmogorov solution."""
    forward, backward = 0.4, 1.1
    moved = -np.expm1(-(forward + backward) * duration)
    p01 = forward * moved / (forward + backward)
    p10 = backward * moved / (forward + backward)
    expected = np.array([[1 - p01, p01], [p10, 1 - p10]])
    qmatrix = np.array([[-forward, forward], [backward, -backward]])
    np.testing.assert_allclose(
        uniformization(qmatrix, duration), expected, atol=2e-14, rtol=0
    )


def test_uniformization_composition_and_infinitesimal_rates():
    """Validate timing and off-diagonal rate interpretation independently."""
    qmatrix = generator(CASES["ard_directional"])
    np.testing.assert_allclose(
        uniformization(qmatrix, 0.3) @ uniformization(qmatrix, 0.7),
        uniformization(qmatrix, 1.0),
        atol=1e-14,
        rtol=0,
    )
    np.testing.assert_allclose(
        (uniformization(qmatrix, 1e-7) - np.eye(4)) / 1e-7,
        qmatrix,
        atol=3e-7,
        rtol=0,
    )


def test_equal_observed_rates_factor_into_independent_component_processes():
    """Identical regimes give the Kronecker product transition law."""
    case = CASES["equal_observed_rates"]
    observed = np.array(case["observed"][0], dtype=float)
    hidden = np.array(case["hidden"], dtype=float)
    np.fill_diagonal(observed, -observed.sum(axis=1))
    np.fill_diagonal(hidden, -hidden.sum(axis=1))
    for duration in [0, 0.3, 2, 30]:
        expected = np.kron(
            uniformization(observed, duration), uniformization(hidden, duration)
        )
        np.testing.assert_allclose(
            uniformization(generator(case), duration), expected, atol=2e-14
        )
    np.testing.assert_allclose(
        root_probabilities(case), np.kron([0.7, 0.3], [0.2, 0.8])
    )


def test_hand_written_compound_generator_and_stationary_root():
    """Check observed-major layout and direct rate interpretation explicitly."""
    expected = np.array(
        [
            [-0.5, 0.3, 0.2, 0],
            [0.1, -1.3, 0, 1.2],
            [0.4, 0, -0.7, 0.3],
            [0, 0.7, 0.1, -0.8],
        ]
    )
    np.testing.assert_allclose(generator(CASES["ard_directional"]), expected)
    case = CASES["one_hidden_stationary"]
    np.testing.assert_allclose(
        root_probabilities(case) @ generator(case), 0, atol=1e-14
    )


def test_zero_edges_preserve_both_components_exactly():
    """Every zero-branch tip copies the sampled compound root state."""
    name = "zero_and_saturated_edges"
    samples = sample_case(name, 30, BASE_SEED)
    tree = toytree.tree(CASES[name]["newick"])
    np.testing.assert_array_equal(samples[:, 0], samples[:, tree.treenode.idx])


@pytest.mark.parametrize("name", ["er_switching", "ard_directional"])
def test_branch_unit_conversion_with_inverse_rate_conversion(name):
    """Changing time units preserves the complete compound-node realization."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    rescaled = tree.set_node_data("dist", {n.idx: n.dist * 1000 for n in tree})
    kwargs = dict(
        nstates=2,
        model=case["model"],
        nhidden=2,
        hidden_model=case["hidden_model"],
        root_prior=case["prior"],
        seed=16,
    )
    original = tree.pcm.simulate_discrete_hidden_trait(
        params={"observed_rates": case["observed"], "hidden_rates": case["hidden"]},
        **kwargs,
    )
    converted = rescaled.pcm.simulate_discrete_hidden_trait(
        params={
            "observed_rates": np.asarray(case["observed"]) / 1000,
            "hidden_rates": np.asarray(case["hidden"]) / 1000,
        },
        **kwargs,
    )
    np.testing.assert_array_equal(original.to_numpy(), converted.to_numpy())


@pytest.mark.parametrize("defect", ["compound_decoding", "ancestral_dependence"])
def test_enumerated_checks_reject_incorrect_complete_path(defect):
    """Detect decoding errors or broken ancestry despite retained marginals."""
    name = "ard_directional"
    samples = sample_case(name, 3000, BASE_SEED)
    assert score_case(name, samples)["passed"]
    if defect == "compound_decoding":
        samples = (samples % 2) * 2 + samples // 2
    else:
        # Each node's marginal remains unchanged while root/descendant coupling
        # is broken; the node/pair and complete-tree checks must reject this.
        samples[:, -1] = samples[::-1, -1]
    assert not score_case(name, samples)["passed"]


def test_irreversible_reference_excludes_observed_and_hidden_reversals():
    """Unreachable node assignments have exact zero reference probability."""
    states, probabilities = enumerate_distribution("reducible_irreversible")
    tree = toytree.tree(CASES["reducible_irreversible"]["newick"])
    impossible = np.zeros(len(states), dtype=bool)
    for node in tree:
        if node.up is not None:
            impossible |= (states[:, node.up.idx] // 2) > (states[:, node.idx] // 2)
            impossible |= (states[:, node.up.idx] % 2) > (states[:, node.idx] % 2)
    assert np.all(probabilities[impossible] == 0)
