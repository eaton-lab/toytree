"""Independent distribution references and public threshold simulation gates."""

import numpy as np
import pytest
from scipy.stats import norm

import toytree
from validation.pcm_simulation import run_threshold_analytic as study


@pytest.mark.parametrize("name", study.CASES)
def test_complete_public_threshold_path(name):
    """Check both liability and categorical laws through the public API."""
    result = study.check_case(name, 3000)
    assert result["passed"], [
        c for c in result["checks"] + result["deterministic_checks"] if not c["passed"]
    ]


def test_shared_path_reference_has_known_covariance():
    """Anchor covariance construction to a hand-calculated three-tip matrix."""
    case = study.CASES["ordered_nonultrametric"]
    tree = toytree.tree(case["newick"])
    mean, cov = study.gaussian_reference(tree, case)
    np.testing.assert_allclose(
        cov[:3, :3], 0.8 * np.array([[1, 0.7, 0], [0.7, 1.2, 0], [0, 0, 1]])
    )
    np.testing.assert_array_equal(mean, 0.3)


def test_rectangle_oracle_independence_and_perfect_correlation():
    """Check interval integration against exact independent and singular laws."""
    assert study.rectangle_probability((-np.inf, 0), (-np.inf, 0), 0, 1, 1, 0) == 0.25
    assert study.rectangle_probability((-np.inf, 0), (-np.inf, 0), 0, 1, 1, 1) == 0.5
    assert study.rectangle_probability(
        (-np.inf, 0), (-np.inf, 0), 0, 1, 1, 0.5
    ) == pytest.approx(1 / 3, abs=1e-12)
    assert study.rectangle_probability((-1, 1), (-1, 1), 0, 0, 1, 0) == pytest.approx(
        norm.cdf(1) - norm.cdf(-1)
    )


@pytest.mark.parametrize("defect", ["wrong_cut", "wrong_covariance", "wrong_variance"])
def test_negative_controls_are_rejected(defect):
    """Prove sensitivity to category, variance, and ancestry dependence errors."""
    name = "ordered_nonultrametric"
    samples = study.sample_case(name, 3000, 991)
    assert study.score_case(name, samples)["passed"]
    if defect == "wrong_cut":
        samples[:, :, 0] = (samples[:, :, 1] >= -0.2) + (
            samples[:, :, 1] >= 1.0
        ).astype(int)
    elif defect == "wrong_covariance":
        rng = np.random.default_rng(992)
        for node in range(samples.shape[1] - 1):
            samples[:, node, :] = samples[rng.permutation(len(samples)), node, :]
    else:
        samples[:, :, 1] = 0.3 + 1.5 * (samples[:, :, 1] - 0.3)
        samples[:, :, 0] = sum(
            samples[:, :, 1] >= cut for cut in study.CASES[name]["thresholds"]
        )
    assert not study.score_case(name, samples)["passed"]


def test_unit_rescaling_preserves_draws():
    """Changing time units and reciprocal diffusion preserves seeded values."""
    tree = toytree.tree("((a:.3,b:.5):.7,c:1);")
    scaled = toytree.tree("((a:3,b:5):7,c:10);")
    a = tree.pcm.simulate_discrete_threshold_trait([0, 0.9], sigma2=0.8, seed=17)
    b = scaled.pcm.simulate_discrete_threshold_trait([0, 0.9], sigma2=0.08, seed=17)
    np.testing.assert_allclose(a, b, atol=1e-14)


@pytest.mark.parametrize("rho", [0.99, 1 - 1e-9, 1 - 1e-13])
def test_near_singular_rectangle_matches_exact_orthant(rho):
    """Resolve narrow conditional transitions without rounding rho to one."""
    expected = 0.25 + np.arcsin(rho) / (2 * np.pi)
    observed = study.rectangle_probability((-np.inf, 0), (-np.inf, 0), 0, 1, 1, rho)
    assert observed == pytest.approx(expected, abs=study.QUADRATURE_ERROR / 10, rel=0)


def test_nonunit_perfect_covariance_avoids_normalization_roundoff():
    """An exact shared zero edge remains deterministic at nonunit variance."""
    variance = 0.7 * 0.6
    observed = study.rectangle_probability(
        (-np.inf, 0), (-np.inf, 0), 0, variance, variance, variance
    )
    assert observed == 0.5
