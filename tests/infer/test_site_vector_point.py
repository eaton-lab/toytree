"""Exact point arithmetic, odd tails, missing sites, and cancellation fallback."""

import numpy as np
import pytest

import toytree


@pytest.mark.parametrize("nsites", range(1, 10))
@pytest.mark.parametrize("family", ["JC69", "HKY85", "GTR"])
def test_point_and_tail_match_scalar(nsites, family):
    """Retain exact objectives and derivatives for tails and fragile states."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_coordinate_numba import prepare_edge
    from toytree.infer.src.likelihood._sequence_mixture_coordinate_numba import constant_point
    from toytree.infer.src.likelihood._sequence_site_vector_numba import constant_point as point

    rng = np.random.default_rng(nsites)
    options = {} if family == "JC69" else {"base_frequencies": [0.1, 0.2, 0.3, 0.4]}
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    left = rng.random((1, nsites, 4))
    right = rng.random((1, nsites, 4))
    # An incompatible pattern forces the positive-state fallback near zero.
    left[0, 0] = [1, 0, 0, 0]
    right[0, 0] = [0, 1, 0, 0]
    scales = rng.normal(size=(1, nsites))
    coeff, scales = prepare_edge(
        left,
        right,
        scales,
        np.zeros_like(scales),
        np.sqrt(model._pi),
        model._eigenvectors,
    )
    unknown = np.arange(nsites) % 3 == 2
    data = (
        coeff,
        scales,
        left,
        right,
        np.ones(1),
        np.ones(1),
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
        model._q,
        model._q @ model._q,
        np.arange(1, nsites + 1, dtype=float),
        unknown,
        float(sum(range(1, nsites + 1))),
    )
    columns = np.ascontiguousarray(coeff[0].T)
    columns.flags.writeable = False
    for length in (0.0, 1e-14, 0.01, 0.5, 10.0):
        expected = constant_point(length, data)
        actual = point(length, (data, columns))
        np.testing.assert_array_equal(actual, expected)
    unknown[:] = True
    np.testing.assert_array_equal(point(0.0, (data, columns)), [0, 0, 0])


def test_four_site_contributions_keep_operation_order():
    """Compare each vector lane to independently accumulated scalar terms."""
    numba = pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_site_vector_numba import contributions

    @numba.njit
    def call(values, start, decay, rates):
        return contributions(values, start, decay, rates)

    rng = np.random.default_rng(32)
    values = rng.normal(size=(4, 12)) * 10.0 ** rng.integers(-20, 20, (4, 12))
    decay = (1.0, 0.1, 0.00001, 0.99)
    rates = (0.0, -0.1, -2.0, -3.0)
    for start in (0, 1, 5, 8):
        expected = np.zeros((4, 4))
        for state in range(4):
            for lane in range(4):
                value = values[state, start + lane] * decay[state]
                expected[0, lane] += value
                expected[1, lane] += value * rates[state]
                expected[2, lane] += value * rates[state] * rates[state]
                expected[3, lane] += abs(value)
        np.testing.assert_array_equal(call(values, start, decay, rates), expected)
