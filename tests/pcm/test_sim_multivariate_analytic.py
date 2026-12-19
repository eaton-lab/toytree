"""Independent complete-path checks for multivariate trait simulation."""

from copy import deepcopy

import numpy as np
import pytest

import toytree
from validation.pcm_simulation.run_multivariate_analytic import (
    BASE_SEED,
    CASES,
    branch_law,
    check_case,
    gaussian_reference,
    score_case,
)


@pytest.mark.parametrize("name", CASES)
def test_public_joint_gaussian_distribution(name):
    """Validate the complete public path against independent joint laws."""
    stream = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))[
        list(CASES).index(name)
    ]
    report = check_case(name, 3000, int(stream.generate_state(1)[0]))
    assert report["passed"], report


@pytest.mark.parametrize("name", ["bm_nonultrametric", "ou_diagonal", "eb_mixed"])
def test_reference_matches_closed_form_shared_path_covariance(name):
    """Check every node-trait covariance against closed-form shared paths."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    mean, covariance, _ = gaussian_reference(tree, case)
    paths = [set(n.iter_ancestors(include_self=True)) for n in tree]
    times = [sum(n.dist for n in path if not n.is_root()) for path in paths]
    rate = np.asarray(case["params"] if case["model"] == "BM" else case["params"][0])
    expected = np.zeros_like(covariance)
    for i, first in enumerate(paths):
        for j, second in enumerate(paths):
            shared = max(times[n.idx] for n in first & second)
            for a in range(2):
                for b in range(2):
                    value = rate[a, b] * shared
                    if case["model"] == "OU":
                        alpha = np.diag(case["params"][1])
                        summed = alpha[a] + alpha[b]
                        value = rate[a, b] * (-np.expm1(-summed * shared)) / summed
                        value *= np.exp(
                            -alpha[a] * (times[i] - shared)
                            - alpha[b] * (times[j] - shared)
                        )
                    elif case["model"] == "EB":
                        summed = sum(case["params"][1][k] for k in (a, b)) / 2
                        value = rate[a, b] * np.expm1(summed * shared) / summed
                    expected[2 * i + a, 2 * j + b] = value
    np.testing.assert_allclose(covariance, expected, atol=3e-12, rtol=3e-12)
    assert np.isfinite(mean).all()


@pytest.mark.parametrize("name", ["ou_coupled_polytomy", "ou_neutral", "ou_regimes"])
def test_ou_reference_infinitesimal_law_and_composition(name):
    """Anchor the independent OU integrator to drift and composition laws."""
    case = CASES[name]
    params = case["params"] if "regimes" not in case else case["params"]["slow"]
    node = "ancestor"
    trans, shift, covariance = branch_law(case, node, 0, 1e-7)
    attraction = np.asarray(params[1])
    np.testing.assert_allclose((np.eye(2) - trans) / 1e-7, attraction, atol=2e-7)
    np.testing.assert_allclose(covariance / 1e-7, params[0], atol=3e-7)
    first = branch_law(case, node, 0, 0.2)
    second = branch_law(case, node, 0.2, 0.3)
    full = branch_law(case, node, 0, 0.5)
    np.testing.assert_allclose(full[0], second[0] @ first[0], atol=1e-12)
    np.testing.assert_allclose(full[1], second[0] @ first[1] + second[1], atol=1e-12)
    np.testing.assert_allclose(
        full[2], second[0] @ first[2] @ second[0].T + second[2], atol=1e-12
    )


@pytest.mark.parametrize("name", ["bm_nonultrametric", "ou_diagonal", "eb_mixed"])
def test_public_generator_preserves_branch_unit_conversion(name):
    """Changing time units and reciprocal rates preserves seeded outcomes."""
    case = deepcopy(CASES[name])
    tree = toytree.tree(case.pop("newick"))
    converted = tree.set_node_data("dist", {n.idx: n.dist * 1000 for n in tree})
    first = tree.pcm.simulate_multivariate_continuous_trait(**case, seed=491)
    if case["model"] == "BM":
        case["params"] = np.asarray(case["params"]) / 1000
    else:
        case["params"] = tuple(np.asarray(value) / 1000 for value in case["params"])
    second = converted.pcm.simulate_multivariate_continuous_trait(**case, seed=491)
    np.testing.assert_allclose(first, second, atol=1e-11, rtol=1e-11)


@pytest.mark.parametrize("error", ["mean", "variance", "dependence"])
def test_validation_rejects_wrong_joint_distributions(error):
    """Negative controls test power against marginal and dependence defects."""
    case = CASES["bm_nonultrametric"]
    tree = toytree.tree(case["newick"])
    mean, covariance, _ = gaussian_reference(tree, case)
    rng = np.random.default_rng(810)
    samples = rng.multivariate_normal(mean, covariance, size=3000).reshape(
        3000, tree.nnodes, 2
    )
    # Independent reference draws are controls, not the generator validation.
    samples[:, tree.treenode.idx] = case["root_states"]
    assert score_case("bm_nonultrametric", samples)["passed"]
    if error == "mean":
        samples[:, 0, 0] += 1
    elif error == "variance":
        samples[:, 0, 0] = mean[0] + 2 * (samples[:, 0, 0] - mean[0])
    else:
        # Preserve every univariate node distribution while breaking covariance.
        samples[:, 0, 0] = samples[rng.permutation(len(samples)), 0, 0]
    assert not score_case("bm_nonultrametric", samples)["passed"]
