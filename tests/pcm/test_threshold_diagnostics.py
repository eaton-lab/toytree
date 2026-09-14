"""MCMC diagnostics against independent R posterior fixtures and invariants."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from toytree.pcm.src.traits._threshold_diagnostics import chain_diagnostics

FIXTURES = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
REFERENCES = pd.read_csv(FIXTURES / "r_threshold_diagnostics.csv")
DRAWS = pd.read_csv(
    FIXTURES / "r_threshold_diagnostic_draws.csv", float_precision="round_trip"
)


@pytest.mark.parametrize("case", REFERENCES["case"])
def test_diagnostics_match_r_posterior(case):
    """Check all five diagnostics, including undefined quantities, against R."""
    data = DRAWS[DRAWS["case"] == case]
    draws = data.pivot(index="chain", columns="draw", values="value").to_numpy()
    expected = REFERENCES.set_index("case").loc[case]
    result = chain_diagnostics(draws)
    for name, value in result.items():
        np.testing.assert_allclose(
            value,
            expected[name],
            rtol=2e-11,
            atol=2e-12,
            equal_nan=True,
            err_msg=f"{case}: {name}",
        )


@pytest.mark.parametrize("scale", [1e-200, 1e200, -3])
def test_diagnostics_are_independent_of_liability_units(scale):
    """Physical rescaling preserves diagnostics and rescales the mean's MCSE."""
    draws = np.random.default_rng(4).normal(size=(3, 1001))
    expected = chain_diagnostics(draws)
    result = chain_diagnostics(draws * scale)
    for name in ("rhat", "ess_bulk", "ess_tail", "ess_mean"):
        np.testing.assert_allclose(result[name], expected[name], rtol=1e-12)
    assert result["mcse_mean"] / abs(scale) == pytest.approx(expected["mcse_mean"])


def test_incomplete_and_constant_chains_have_no_convergence_claim():
    """Unfinished or unmoving draws must not receive artificial perfect scores."""
    for value in [np.nan, np.inf, 0.0, 3.0]:
        draws = np.full((4, 20), value)
        assert all(np.isnan(x) for x in chain_diagnostics(draws).values())


def test_chain_order_and_reversal_preserve_diagnostics():
    """Ordering chains and reversing time preserve the symmetric estimators."""
    draws = np.random.default_rng(105).normal(size=(4, 99))
    expected = chain_diagnostics(draws)
    result = chain_diagnostics(draws[::-1, ::-1])
    np.testing.assert_allclose(
        list(result.values()), list(expected.values()), rtol=1e-12
    )


def test_detects_location_and_scale_nonmixing():
    """Folded R-hat catches scale differences missed by location-only checks."""
    draws = np.random.default_rng(33).normal(size=(4, 1000))
    assert chain_diagnostics(draws)["rhat"] < 1.01
    assert chain_diagnostics(draws + np.arange(4)[:, None])["rhat"] > 1.3
    assert chain_diagnostics(draws * np.array([0.1, 0.2, 3, 5])[:, None])["rhat"] > 1.3


@pytest.mark.parametrize("shape", [(100,), (1, 100), (4, 5), (4, 20, 2)])
def test_invalid_diagnostic_shapes_raise(shape):
    """Avoid plausible numbers from arrays lacking sufficient chain structure."""
    with pytest.raises(ValueError, match="two chains and six draws"):
        chain_diagnostics(np.zeros(shape))
