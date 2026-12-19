"""Compiled transitions preserve checked spectral probabilities."""

import numpy as np
import pytest
from scipy.linalg import expm

import toytree
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions, transitions
from toytree.utils import ToytreeError

pytest.importorskip("numba")


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
def test_probabilities(family):
    """Match NumPy and independent matrix exponentials over six families."""
    options = (
        {} if family in ("JC69", "K80") else {"base_frequencies": [0.1, 0.2, 0.3, 0.4]}
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    lengths = np.array([0.0, 1e-12, 0.001, 0.1, 1.0, 100.0, 0.1])
    rates = np.array([0.0, 0.01, 1.0, 3.0])
    actual = compiled_transitions(model, lengths, rates)
    expected = transitions(model, lengths, rates)
    np.testing.assert_allclose(actual, expected, atol=1e-14, rtol=1e-12)
    for i, length in enumerate(lengths):
        for j, rate in enumerate(rates):
            np.testing.assert_allclose(
                actual[i, j], expm(model._q * length * rate), atol=1e-13, rtol=1e-12
            )
    np.testing.assert_allclose(actual.sum(axis=-1), 1, atol=1e-15)
    assert (actual >= 0).all()
    np.testing.assert_array_equal(actual[0, 0], np.eye(4))


@pytest.mark.parametrize("length", [-1.0, np.nan, np.inf, 1e308])
def test_invalid_distances(length):
    """Reject invalid rate-scaled lengths before evaluating exponentials."""
    model = toytree.infer.NucleotideModel("JC69")
    for method in (transitions, compiled_transitions):
        with pytest.raises(ToytreeError, match="finite and nonnegative"):
            method(model, np.array([length]), np.array([2.0]))


@pytest.mark.parametrize("fault", ["nonfinite", "row_sum", "negative"])
def test_precision_failures(fault):
    """Retain finite, nonnegative, and row-sum precision checks."""
    model = toytree.infer.NucleotideModel("JC69")
    if fault == "nonfinite":
        model._eigenvectors[0, 0] = np.nan
    elif fault == "row_sum":
        model._eigenvectors[:] *= 2
    else:
        model._eigenvalues[:] = 1
    for method in (transitions, compiled_transitions):
        with pytest.raises(ToytreeError, match="lost numerical precision"):
            method(model, np.array([1.0]), np.array([1.0]))
