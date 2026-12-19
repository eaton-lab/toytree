"""Independent short-branch probabilities, including rare destination bases."""

import numpy as np
import pytest
from scipy.linalg import expm

from toytree.infer import NucleotideModel
from toytree.infer.src.search._sequence_nni_backend import transitions


@pytest.mark.parametrize("family", ["F81", "HKY85", "GTR"])
@pytest.mark.parametrize("rare", [1e-4, 1e-6, 1e-9])
def test_short_transitions(family, rare):
    """Retain relative accuracy for rare, tiny off-diagonal probabilities."""
    options = {"base_frequencies": [rare, 0.2, 0.3, 0.5 - rare]}
    if family == "HKY85":
        options["kappa"] = 1000
    if family == "GTR":
        options["exchangeabilities"] = [0.001, 1000, 0.1, 2, 10, 1]
    model = NucleotideModel(family, **options)
    lengths = np.array([0.0, 1e-16, 1e-12, 1e-8, 1e-4, 0.1, 10.0])
    matrices = transitions(model, lengths, [1.0])[:, 0]
    for length, matrix in zip(lengths, matrices):
        reference = expm(model.q_matrix * length)
        for actual in (matrix, model.transition_matrix(length)):
            np.testing.assert_allclose(actual, reference, rtol=2e-9, atol=2e-15)
            if 0 < length <= 1e-8:
                mask = ~np.eye(4, dtype=bool)
                np.testing.assert_allclose(
                    actual[mask], reference[mask], rtol=2e-9, atol=0
                )
        np.testing.assert_allclose(matrix.sum(axis=1), 1.0, atol=1e-15)
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni_backend import compiled_transitions

    compiled = compiled_transitions(model, lengths, [1.0])[:, 0]
    np.testing.assert_allclose(compiled, matrices, rtol=2e-9, atol=2e-15)
    mask = ~np.eye(4, dtype=bool)
    for i in (1, 2, 3):
        reference = expm(model.q_matrix * lengths[i])
        np.testing.assert_allclose(
            compiled[i][mask], reference[mask], rtol=2e-9, atol=0
        )
