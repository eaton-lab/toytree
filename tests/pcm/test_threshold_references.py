"""Analytic cross-checks of the independent threshold quadrature references."""

import numpy as np
import pytest
from scipy.special import ndtr

from validation.pcm_inference.threshold_references import star_root_moments


@pytest.mark.parametrize("durations", [[0.2, 1.3], [1.0, 1.0], [3.0, 0.1]])
@pytest.mark.parametrize("states", [[1, 1], [0, 1], [0, 0]])
def test_two_tip_binary_probabilities_match_gaussian_orthant_formula(durations, states):
    """A bivariate centered orthant has a closed-form arcsine probability."""
    rho = 4 / np.sqrt((4 + durations[0]) * (4 + durations[1]))
    reference = 0.25 + (1 if states[0] == states[1] else -1) * np.arcsin(rho) / (
        2 * np.pi
    )
    result = star_root_moments(durations, states, [0.0])
    assert result["probability"] == pytest.approx(reference, abs=1e-11)


@pytest.mark.parametrize("duration", [0.01, 0.5, 3.0, 100.0])
def test_one_positive_tip_root_moments_match_skew_normal_formula(duration):
    """Selection on a positive normal tip induces known root moments."""
    result = star_root_moments([duration], [1], [0.0])
    assert result["probability"] == pytest.approx(0.5, abs=1e-12)
    assert result["mean"] == pytest.approx(
        4 * np.sqrt(2 / np.pi) / np.sqrt(4 + duration), abs=1e-11
    )
    assert result["variance"] == pytest.approx(
        4 - (2 / np.pi) * 16 / (4 + duration), abs=1e-11
    )


def test_fixed_root_ordered_categories_factorize():
    """Three states with an explicitly fixed root reduce to independent events."""
    result = star_root_moments(
        [0.3, 0.7], [0, 2], [-0.5, 0.8], root_mean=0.2, root_sd=0
    )
    expected = ndtr((-0.5 - 0.2) / np.sqrt(0.3)) * ndtr((0.2 - 0.8) / np.sqrt(0.7))
    assert result["probability"] == pytest.approx(expected, abs=1e-13)
    assert result["mean"] == 0.2 and result["variance"] == 0


def test_missing_data_leave_the_proper_prior_unchanged():
    """No interval evidence must integrate to one and retain the root prior."""
    result = star_root_moments(
        [0.0, 1.0], [-1, -1], [0.0, 1.0], root_mean=0.7, root_sd=1.2
    )
    assert result["probability"] == pytest.approx(1.0)
    assert result["mean"] == pytest.approx(0.7)
    assert result["variance"] == pytest.approx(1.44)


def test_zero_edges_and_fixed_root_equalities_are_not_smoothed():
    """Conflicting zero-edge categories are impossible; equality enters state 1."""
    assert star_root_moments([0.0, 0.0], [0, 1], [0.0])["probability"] == 0
    assert star_root_moments([0.0], [1], [0.0], root_sd=0)["probability"] == 1
    impossible = star_root_moments([0.0], [0], [0.0], root_sd=0)
    assert impossible["probability"] == 0 and impossible["mean"] is None
    assert star_root_moments([0.0], [1], [0.0])["probability"] == pytest.approx(0.5)


def test_root_category_numerators_partition_the_likelihood():
    """Root-interval integration supplies valid posterior category references."""
    cuts = [0.0, 0.9]
    denominator = star_root_moments([0.4, 1.2], [0, 2], cuts)["probability"]
    bounds = [-np.inf, *cuts, np.inf]
    numerators = [
        star_root_moments([0.4, 1.2], [0, 2], cuts, root_interval=(a, b))["probability"]
        for a, b in zip(bounds[:-1], bounds[1:])
    ]
    assert sum(numerators) == pytest.approx(denominator, abs=1e-12)
    assert np.all(np.array(numerators) > 0)


def test_free_gap_integral_recovers_unobserved_lognormal_prior():
    """Without observations the independent integral has exact prior moments."""
    from validation.pcm_inference.threshold_references import fixed_root_gap_moments

    for mean, sd in [(0.0, 1.0), (-0.3, 0.7)]:
        ref = fixed_root_gap_moments(
            [0.3, 0.8], [-1, -1], log_gap_mean=mean, log_gap_sd=sd
        )
        assert ref["probability"] == pytest.approx(1.0, abs=1e-11)
        assert ref["log_gap_mean"] == pytest.approx(mean, abs=1e-11)
        assert ref["log_gap_variance"] == pytest.approx(sd**2, abs=1e-11)
        assert ref["gap_mean"] == pytest.approx(np.exp(mean + sd**2 / 2), rel=1e-11)
        assert ref["gap_variance"] == pytest.approx(
            np.expm1(sd**2) * np.exp(2 * mean + sd**2), rel=1e-11
        )


def test_free_gap_integral_exact_zero_edge_constraint():
    """A known category at a fixed positive root truncates its log-gap prior."""
    from scipy.stats import truncnorm

    from validation.pcm_inference.threshold_references import fixed_root_gap_moments

    ref = fixed_root_gap_moments([0.0], [2], root=1.0)
    assert ref["probability"] == pytest.approx(0.5)
    assert ref["log_gap_mean"] == pytest.approx(truncnorm.mean(-np.inf, 0.0))
    assert ref["log_gap_variance"] == pytest.approx(truncnorm.var(-np.inf, 0.0))
