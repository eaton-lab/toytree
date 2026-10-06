"""Batched diagnostics preserve the independent scalar and R fixture targets."""

import importlib

import numpy as np
import pytest

from tests.pcm.test_threshold_diagnostics import DRAWS, REFERENCES
from toytree.pcm.src.traits._threshold_diagnostics import (
    chain_diagnostics,
    chain_diagnostics_batch,
)


@pytest.mark.parametrize("case", REFERENCES["case"])
def test_batch_matches_r_fixtures(case):
    """Duplicate columns cannot change pooled ranks or finite-sample conventions."""
    frame = DRAWS[DRAWS["case"] == case]
    draws = frame.pivot(index="chain", columns="draw", values="value").to_numpy()
    actual = chain_diagnostics_batch(np.stack([draws, draws * -3], axis=2))
    for column in range(2):
        expected = chain_diagnostics(draws * (1 if column == 0 else -3))
        for name, value in expected.items():
            np.testing.assert_allclose(
                actual[name][column], value, rtol=2e-11, atol=2e-12, equal_nan=True
            )


@pytest.mark.parametrize("length", [6, 7, 10, 99, 1000])
def test_mixed_batch_and_summary_match_scalar(length):
    """Each column has its own autocorrelation, stopping point and invalid state."""
    module = importlib.import_module(
        "toytree.pcm.src.traits.fit_discrete_threshold_mcmc"
    )
    values = np.random.default_rng(34).normal(size=(4, length, 12))
    values[:, :, 1] = np.cumsum(values[:, :, 1], axis=1)
    values[:, :, 2] = np.round(values[:, :, 2])
    values[:, :, 3] = 1
    values[:, :, 4] *= 1e-200
    values[:, :, 5] *= 1e200
    values[:, :, 6] += np.arange(4)[:, None] * 3
    values[:, :, 7] *= (-1.0) ** np.arange(length)
    actual = chain_diagnostics_batch(values)
    for column in range(values.shape[-1]):
        expected = chain_diagnostics(values[:, :, column])
        for name, value in expected.items():
            np.testing.assert_allclose(
                actual[name][column], value, rtol=2e-11, atol=2e-12, equal_nan=True
            )
    fixed = np.zeros(12, dtype=bool)
    fixed[3] = True
    summaries = module._summarize_block(values, fixed, True)
    for column, actual in enumerate(summaries):
        expected = module._summarize(values[:, :, column], fixed[column], True)
        assert list(actual) == list(expected)
        for key, value in expected.items():
            if key in ("fixed", "status"):
                assert actual[key] == value
            else:
                np.testing.assert_allclose(
                    actual[key], value, rtol=2e-11, atol=2e-12, equal_nan=True
                )
    values[0, 0, 0] = np.nan
    assert all(np.isnan(v[0]) for v in chain_diagnostics_batch(values).values())
