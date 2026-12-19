"""Independent complete-path checks for paired binary character simulation."""

from copy import deepcopy

import numpy as np
import pytest

import toytree
from validation.pcm_simulation.run_correlated_analytic import (
    BASE_SEED,
    CASES,
    LABELS,
    NAMES,
    check_case,
    enumerate_distribution,
    generator,
    score_case,
    transition_law,
)


@pytest.mark.parametrize("name", CASES)
def test_public_compound_and_decoded_distributions(name):
    """Check complete simulations, marginals, and compound/component pairs."""
    stream = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))[
        list(CASES).index(name)
    ]
    report = check_case(name, 3000, int(stream.generate_state(1)[0]))
    assert report["passed"], report


def binary_transition(forward, reverse, duration):
    """Evaluate the closed-form binary CTMC law, independently of uniformization."""
    total = forward + reverse
    if total == 0:
        return np.eye(2)
    changed = -np.expm1(-total * duration)
    return np.array(
        [
            [1 - forward * changed / total, forward * changed / total],
            [reverse * changed / total, 1 - reverse * changed / total],
        ]
    )


@pytest.mark.parametrize("duration", [0.0, 1e-8, 0.7, 50.0])
def test_independent_reference_factors_into_closed_form_binary_laws(duration):
    """Anchor both the product ordering and reference uniformization series."""
    case = CASES["independent_product_root"]
    expected = np.kron(
        binary_transition(0.7, 0.5, duration), binary_transition(0.6, 0.4, duration)
    )
    np.testing.assert_allclose(
        transition_law(case, duration), expected, atol=2e-12, rtol=0
    )


@pytest.mark.parametrize("name", CASES)
def test_reference_has_generator_derivative_and_semigroup_law(name):
    """Check every direction, structural zero, and compound transition law."""
    case = CASES[name]
    np.testing.assert_allclose(
        (transition_law(case, 1e-7) - np.eye(4)) / 1e-7,
        generator(case),
        atol=4e-7,
        rtol=0,
    )
    np.testing.assert_allclose(
        transition_law(case, 0.5),
        transition_law(case, 0.2) @ transition_law(case, 0.3),
        atol=2e-12,
        rtol=0,
    )


def test_joint_prior_association_is_separate_from_independent_rates():
    """Independent Q does not erase an associated initial root distribution."""
    product_case = CASES["independent_product_root"]
    correlated_case = CASES["independent_correlated_root"]
    np.testing.assert_array_equal(generator(product_case), generator(correlated_case))
    for name, factorizes in [
        ("independent_product_root", True),
        ("independent_correlated_root", False),
    ]:
        case = CASES[name]
        joint = (np.asarray(case["root_prior"]) @ transition_law(case, 0.2)).reshape(
            2, 2
        )
        difference = joint - np.outer(joint.sum(axis=1), joint.sum(axis=0))
        assert (np.max(np.abs(difference)) < 2e-12) == factorizes


@pytest.mark.parametrize("name", ["dependent_asymmetric", "irreversible"])
def test_public_outputs_and_branch_unit_conversion(name):
    """Check retained tip labels, storage, metadata, seeds, and rate units."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    kwargs = dict(
        model=case["model"],
        params=generator(case),
        names=NAMES,
        state_labels=LABELS,
        root_prior=case["root_prior"],
        seed=332,
    )
    full = tree.pcm.simulate_discrete_correlated_trait(**kwargs)
    tips = tree.pcm.simulate_discrete_correlated_trait(
        **kwargs, tips_only=True, inplace=True
    )
    np.testing.assert_array_equal(tips, full.iloc[: tree.ntips])
    np.testing.assert_array_equal(
        tree.get_node_data(list(NAMES)).iloc[: tree.ntips], tips
    )
    converted = tree.set_node_data("dist", {n.idx: n.dist * 1000 for n in tree})
    kwargs["params"] /= 1000
    rescaled = converted.pcm.simulate_discrete_correlated_trait(**kwargs)
    np.testing.assert_array_equal(full, rescaled)


@pytest.mark.parametrize("defect", ["decode", "dependence", "rates"])
def test_validation_rejects_wrong_probabilities_or_decoding(defect):
    """Controls detect wrong state decoding, shared ancestry, and transition rates."""
    name = "dependent_asymmetric"
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    states, probabilities = enumerate_distribution(tree, case)
    rng = np.random.default_rng(817)
    sampled = states[
        rng.choice(len(states), size=3000, p=probabilities / probabilities.sum())
    ]
    samples = np.stack((sampled // 2, sampled % 2), axis=-1)
    assert score_case(name, samples)["passed"]
    if defect == "decode":
        samples[:, :, 0] = 1 - samples[:, :, 0]
    elif defect == "dependence":
        samples[:, 0] = samples[rng.permutation(len(samples)), 0]
    else:
        altered = deepcopy(case)
        altered["rates"] = {
            key: [10 * v for v in values] for key, values in case["rates"].items()
        }
        wrong_states, wrong_probabilities = enumerate_distribution(tree, altered)
        sampled = wrong_states[
            rng.choice(
                len(states),
                size=3000,
                p=wrong_probabilities / wrong_probabilities.sum(),
            )
        ]
        samples = np.stack((sampled // 2, sampled % 2), axis=-1)
    assert not score_case(name, samples)["passed"]


def test_stationary_prior_matches_independent_detailed_balance_solution():
    """Verify stationary root resolution separately from branch transitions."""
    case = CASES["dependent_asymmetric"]
    tree = toytree.tree(case["newick"])
    expected = np.array([4 / 9, 1 / 18, 1 / 18, 4 / 9])
    np.testing.assert_allclose(expected @ generator(case), 0.0, atol=1e-15)
    result = tree.pcm.simulate_discrete_correlated_trait(
        params=generator(case),
        root_prior="stationary",
        seed=851,
    )
    np.testing.assert_allclose(result.attrs["root_prior"], expected, atol=1e-14)
