"""Independent public-API distribution checks for scalar continuous simulation."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

import toytree
from validation.pcm_simulation.run_continuous_analytic import (
    BASE_SEED,
    CASES,
    branch_law,
    check_case,
    gaussian_reference,
    score_samples,
)


@pytest.mark.parametrize("name", CASES)
def test_public_simulations_follow_independent_gaussian_tree_law(name):
    """Means, covariance, branch innovations, and joint shape match their laws."""
    stream = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))[
        list(CASES).index(name)
    ]
    result = check_case(name, nreplicates=3000, seed=int(stream.generate_state(1)[0]))
    assert result["passed"], result


@pytest.mark.parametrize("name", ["bm_nonultrametric", "ou_shifted", "eb_decelerating"])
def test_joint_reference_matches_independent_shared_path_formulas(name):
    """Check the loading construction and quadrature against closed-form kernels."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    means, covariance, _ = gaussian_reference(tree, case)
    paths = [set(node.iter_ancestors(include_self=True)) for node in tree]
    times = np.array([sum(n.dist for n in path if not n.is_root()) for path in paths])
    sigma2 = case["params"] if case["model"] == "BM" else case["params"][0]
    expected = np.zeros_like(covariance)
    for i, first in enumerate(paths):
        for j, second in enumerate(paths):
            shared_time = max(times[n.idx] for n in first & second)
            if case["model"] == "BM":
                expected[i, j] = sigma2 * shared_time
            elif case["model"] == "EB":
                r = case["params"][1]
                expected[i, j] = sigma2 * np.expm1(r * shared_time) / r
            else:
                alpha = case["params"][1]
                expected[i, j] = (
                    sigma2
                    / (2 * alpha)
                    * (
                        np.exp(-alpha * (times[i] + times[j] - 2 * shared_time))
                        - np.exp(-alpha * (times[i] + times[j]))
                    )
                )
    expected_mean = np.full(tree.nnodes, case["root_state"])
    if case["model"] == "OU":
        expected_mean = case["optimum"] + (
            case["root_state"] - case["optimum"]
        ) * np.exp(-case["params"][1] * times)
    np.testing.assert_allclose(means, expected_mean, atol=1e-13, rtol=0)
    np.testing.assert_allclose(covariance, expected, atol=1e-13, rtol=0)


@pytest.mark.parametrize("name", ["bm_regimes", "ou_regimes", "eb_regimes"])
def test_regime_reference_uses_child_edge_parameters_and_absolute_time(name):
    """Check a stem-to-tip path by direct substitution of its two regimes."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    means, covariance, _ = gaussian_reference(tree, case)
    idx = tree.get_nodes("a")[0].idx
    slow, fast = case["params"]["slow"], case["params"]["fast"]
    if case["model"] == "BM":
        expected_mean = case["root_state"]
        expected_variance = slow * 0.35 + fast * 0.2
    elif case["model"] == "OU":
        # Stem attracts toward 3; the child has zero attraction (BM limit).
        expected_mean = 3 + (case["root_state"] - 3) * np.exp(-slow[1] * 0.35)
        expected_variance = (
            slow[0] * (1 - np.exp(-2 * slow[1] * 0.35)) / (2 * slow[1]) + fast[0] * 0.2
        )
    else:
        expected_mean = case["root_state"]
        expected_variance = slow[0] * np.expm1(slow[1] * 0.35) / slow[1]
        expected_variance += (
            fast[0] * (np.exp(fast[1] * 0.55) - np.exp(fast[1] * 0.35)) / fast[1]
        )
    np.testing.assert_allclose(means[idx], expected_mean, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        covariance[idx, idx], expected_variance, atol=1e-13, rtol=0
    )


@pytest.mark.parametrize("model", ["BM", "OU", "EB"])
def test_branch_reference_has_zero_time_and_diffusion_derivative(model):
    """Anchor the independent laws to the intended infinitesimal parameters."""
    case = dict(
        model=model,
        params=0.7 if model == "BM" else [0.7, 0.8],
        root_state=2.0,
        optimum=3.0,
    )
    assert branch_law(case, "a", 0.5, 0) == (1.0, 0.0, 0.0)
    a, b, variance = branch_law(case, "a", 0.5, 1e-7)
    expected = 0.7 * np.exp(0.8 * 0.5) if model == "EB" else 0.7
    np.testing.assert_allclose(variance / 1e-7, expected, rtol=1e-6)
    if model == "OU":
        np.testing.assert_allclose((a * 2 + b - 2) / 1e-7, 0.8, rtol=1e-6)


@pytest.mark.parametrize("name", ["bm_nonultrametric", "ou_shifted", "eb_decelerating"])
def test_public_simulations_respect_branch_unit_conversion(name):
    """Reciprocal time/rate conversion preserves the same seeded realization."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    converted = tree.set_node_data("dist", {n.idx: n.dist * 1000 for n in tree})
    original = {
        k: case[k] for k in ("model", "params", "root_state", "optimum") if k in case
    }
    rescaled = deepcopy(original)
    rescaled["params"] = (
        original["params"] / 1000
        if case["model"] == "BM"
        else tuple(p / 1000 for p in original["params"])
    )
    for seed in range(10):
        first = tree.pcm.simulate_continuous_trait(**original, seed=seed)
        second = converted.pcm.simulate_continuous_trait(**rescaled, seed=seed)
        pd.testing.assert_series_equal(first, second, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("error", ["mean", "variance", "covariance"])
def test_distribution_checks_detect_deliberately_incorrect_samples(error):
    """Negative controls detect wrong moments, including correct marginals alone."""
    case = CASES["bm_nonultrametric"]
    tree = toytree.tree(case["newick"])
    mean, covariance, _ = gaussian_reference(tree, case)
    rng = np.random.default_rng(319)
    samples = rng.multivariate_normal(mean, covariance, size=8000)
    assert score_samples(tree, case, samples)["passed"]
    if error == "mean":
        samples[:, 0] += 0.2
    elif error == "variance":
        samples[:, 0] = mean[0] + 1.3 * (samples[:, 0] - mean[0])
    else:
        # Preserve every marginal distribution but destroy shared ancestry.
        for col in range(tree.nnodes - 1):
            samples[:, col] = rng.permutation(samples[:, col])
    assert not score_samples(tree, case, samples)["passed"]
