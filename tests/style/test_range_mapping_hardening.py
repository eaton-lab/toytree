"""Range mapping contracts and independent exact-arithmetic references."""

import warnings
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.data import get_range_mapped_values as mapped
from toytree.utils import ToytreeError


def exact(value):
    """Represent reference values without casting integers through floats."""
    if isinstance(value, (int, np.integer)):
        return Fraction(int(value))
    return Fraction(*value.as_integer_ratio())


def reference(values, start, end):
    """Compute an independent exact affine mapping before final float rounding."""
    numbers = [exact(i) for i in values]
    low, high = min(numbers), max(numbers)
    return np.array(
        [
            float(exact(start) + (i - low) / (high - low) * (exact(end) - exact(start)))
            for i in numbers
        ]
    )


@pytest.mark.parametrize("data", [[], np.array([]), pd.Series([], dtype="Float64")])
def test_empty_is_not_missing(data):
    """Verify empty is not missing."""
    result = mapped(data, nan_value=None)
    assert result.shape == (0,) and result.dtype == float


@pytest.mark.parametrize("data", [[3], [3, 3], [3, None, 3], [None, 3]])
@pytest.mark.parametrize("bounds", [(2, 8), (8, 2), (-1e308, 1e308), (4, 4)])
def test_constants_use_midpoint(data, bounds):
    """Verify constants use midpoint."""
    midpoint = float((exact(bounds[0]) + exact(bounds[1])) / 2)
    np.testing.assert_array_equal(
        mapped(data, *bounds), [0 if i is None else midpoint for i in data]
    )


@pytest.mark.parametrize("missing", [None, np.nan, pd.NA, pd.NaT])
def test_missing_and_all_missing(missing):
    """Verify missing and all missing."""
    np.testing.assert_array_equal(
        mapped([missing, missing], nan_value=-2), [-2.0, -2.0]
    )
    np.testing.assert_array_equal(mapped([1, missing, 3], 0, 10), [0, 0, 10])
    with pytest.raises(ToytreeError, match="Missing"):
        mapped([missing], nan_value=None)


@pytest.mark.parametrize(
    "data",
    [
        [True, 2],
        [np.bool_(False)],
        ["1", "2"],
        [1, "2"],
        [complex(1, 0)],
        np.array([1 + 2j, 3 + 0j]),
        [np.inf],
        [-np.inf],
        [np.datetime64("2020-01-01")],
        [[1, 2]],
        [[1], [2, 3]],
        {1, 2},
        frozenset([1]),
        {0: 1},
        "12",
        b"12",
        1,
    ],
)
def test_invalid_data_never_coerced(data):
    """Verify invalid data never coerced."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ToytreeError):
            mapped(data)


@pytest.mark.parametrize("key", ["min_value", "max_value", "nan_value"])
@pytest.mark.parametrize(
    "value", [True, np.bool_(True), "2", complex(1, 0), np.inf, np.nan, [], 10**1000]
)
def test_invalid_output_controls_even_for_empty(key, value):
    """Verify invalid output controls even for empty."""
    with pytest.raises(ToytreeError, match=key):
        mapped([], **{key: value})


def test_numpy_controls_and_equal_bounds():
    """Verify numpy controls and equal bounds."""
    np.testing.assert_array_equal(
        mapped([1, 2, np.nan], np.int64(4), np.float32(4), -1), [4, 4, -1]
    )


@pytest.mark.parametrize(
    "index",
    [[0.2, 1.8], [0.0, 1.0], ["0", "1"], [False, True], [0, 0], [-1, 0], [0, 10**100]],
)
def test_invalid_series_indices(index):
    """Verify invalid series indices."""
    with pytest.raises(ToytreeError, match="index"):
        mapped(pd.Series([1, 2], index=index))


def test_nullable_series_sparse_placement_and_immutability():
    """Verify nullable series sparse placement and immutability."""
    data = pd.Series(
        [3, pd.NA, 1], index=pd.Index([4, 2, 0], dtype="Int64"), dtype="Int64"
    )
    original = data.copy(deep=True)
    np.testing.assert_array_equal(mapped(data, 2, 6, -1), [2, -1, -1, -1, 6])
    pd.testing.assert_series_equal(data, original)
    with pytest.raises(ToytreeError, match="Missing"):
        mapped(pd.Series([1, 2], index=[0, 2]), nan_value=None)


def test_invalid_sparse_values_rejected_before_dense_allocation(monkeypatch):
    """Verify invalid sparse values rejected before dense allocation."""
    import toytree.data._src.map_values as module

    def forbidden(*args, **kwargs):
        pytest.fail("Dense allocation preceded validation")

    invalid = pd.Series(["wrong"], index=[10**9])
    gap = pd.Series([1], index=[10**9])
    with monkeypatch.context() as patch:
        patch.setattr(module.np, "full", forbidden)
        with pytest.raises(ToytreeError):
            mapped(invalid)
        with pytest.raises(ToytreeError):
            mapped(gap, nan_value=None)


@pytest.mark.parametrize(
    "values",
    [
        [-1e308, 0.0, 1e308],
        [0.0, 1e308, np.finfo(float).max],
        [1.0, np.nextafter(1.0, 2.0), np.nextafter(np.nextafter(1.0, 2.0), 2.0)],
        [0.0, np.nextafter(0.0, 1.0), np.nextafter(0.0, 1.0) * 2],
        [2**60, 2**60 + 1, 2**60 + 2],
        [10**400, 10**400 + 1, 10**400 + 2],
        [2**53, 2**53 + 1, float(2**53 + 2)],
        [-(10**400), 1.0, 10**400],
        [
            np.longdouble("1.0"),
            np.nextafter(np.longdouble(1), np.longdouble(2)),
            np.longdouble(2),
        ],
    ],
)
@pytest.mark.parametrize(
    "bounds", [(2.0, 8.0), (8.0, 2.0), (-1e308, 1e308), (5e-324, 1e-323)]
)
def test_extremes_against_exact_reference(values, bounds):
    """Verify extremes against exact reference."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        actual = mapped(values, *bounds)
    expected = reference(values, *bounds)
    np.testing.assert_allclose(actual, expected, rtol=2e-15, atol=0)
    assert actual[0] == bounds[0] and actual[-1] == bounds[1]
    assert np.isfinite(actual).all()
    assert np.all(actual >= min(bounds)) and np.all(actual <= max(bounds))
    assert (
        np.all(np.diff(actual / max(abs(i) for i in bounds)) >= 0)
        if bounds[0] < bounds[1]
        else np.all(np.diff(actual) <= 0)
    )


def test_seeded_float_corpus_monotonic_and_accurate():
    """Verify seeded float corpus monotonic and accurate."""
    rng = np.random.default_rng(123)
    values = rng.integers(0, 2**64, size=400, dtype=np.uint64).view(np.float64)
    values = np.sort(values[np.isfinite(values)])
    result = mapped(values, -3, 7)
    np.testing.assert_allclose(
        result, reference(values, -3.0, 7.0), atol=2e-15, rtol=2e-15
    )
    assert np.all(np.diff(result) >= 0)


def fixture():
    """Build a small tree with node and tip domains of different sizes."""
    return toytree.tree("((a:1,b:1):1,c:2);")


def test_feature_raw_precision_sparse_and_roundtrip():
    """Verify feature raw precision sparse and roundtrip."""
    tree = fixture()
    tree[0].x, tree[1].x, tree[2].x = 2**60, 2**60 + 1, 2**60 + 2
    before = tree.write(features=["x"], include_metadata=True)
    expected = [2, 5, 8, 0, 0]
    np.testing.assert_array_equal(tree.get_range_mapped_feature("x", 2, 8), expected)
    np.testing.assert_array_equal(
        toytree.data.get_range_mapped_feature(tree, "x", 2, 8), expected
    )
    restored = toytree.tree(before)
    np.testing.assert_array_equal(
        restored.get_range_mapped_feature("x", 2, 8), expected
    )
    assert tree.write(features=["x"], include_metadata=True) == before


def test_tip_domain_and_switch_validation():
    """Verify tip domain and switch validation."""
    tree = fixture().set_node_data("x", [0, 1, 2, 20, 100])
    np.testing.assert_array_equal(
        tree.get_range_mapped_feature("x", 0, 10, tips_only=np.bool_(True)), [0, 5, 10]
    )
    for value in [1, "yes", None]:
        with pytest.raises(ToytreeError, match="tips_only"):
            tree.get_range_mapped_feature("x", tips_only=value)
    with pytest.raises(ToytreeError, match="not in tree.features"):
        tree.get_range_mapped_feature("absent")


@pytest.mark.parametrize("kind", ["categorical", "probabilities"])
def test_metadata_respected_and_not_mutated(kind):
    """Verify metadata respected and not mutated."""
    values = [1, 2, 1, 2, 1] if kind == "categorical" else [(0.25, 0.75)] * 5
    tree = fixture().set_node_data(
        "x", dict(enumerate(values)), metadata={"type": kind, "state_labels": [1, 2]}
    )
    before = tree.write(features=["x"], include_metadata=True)
    series = tree.get_node_data("x")
    for call in [
        lambda: tree.get_range_mapped_feature("x"),
        lambda: mapped(series),
        lambda: tree.draw(node_sizes="x"),
    ]:
        with pytest.raises(ToytreeError, match=kind):
            call()
    plain = [1, 2, 1] if kind == "categorical" else [v[0] for v in values]
    assert np.isfinite(mapped(plain)).all()
    assert tree.write(features=["x"], include_metadata=True) == before


def test_pandas_categorical_dtype_rejected():
    """Verify pandas categorical dtype rejected."""
    with pytest.raises(ToytreeError, match="categorical"):
        mapped(pd.Series(pd.Categorical([1, 2])))


def test_draw_raw_vs_rescaled_and_defaults():
    """Verify draw raw vs rescaled and defaults."""
    tree = fixture().set_node_data("x", [-1e308, 0, 1e308, None, None])
    _, _, mark = tree.draw(tip_labels_angles="x")
    np.testing.assert_array_equal(mark.tip_labels_angles, [-1e308, 0, 1e308])
    tree = fixture().set_node_data("edge_widths", [0, 1, 2, 3, 4])
    _, _, mark = tree.draw(node_sizes=("edge_widths",), edge_widths=("dist",))
    np.testing.assert_array_equal(mark.node_sizes, [5, 8.75, 12.5, 16.25, 20])
    np.testing.assert_array_equal(
        mark.edge_widths, tree.get_range_mapped_feature("dist", 2, 5)
    )
    _, _, mark = tree.draw(node_sizes="edge_widths")
    np.testing.assert_array_equal(mark.node_sizes, [0, 1, 2, 3, 4])


@pytest.mark.parametrize(
    "value", [(), ("dist", 1, 2, 0, 8), ("dist", [1, 2]), ("", 1, 2)]
)
def test_malformed_mapping_tuples(value):
    """Verify malformed mapping tuples."""
    with pytest.raises(ToytreeError):
        fixture().draw(node_sizes=value)


def test_annotations_masks_and_multitree():
    """Verify annotations masks and multitree."""
    tree = fixture().set_node_data("x", [0, 1, 2, 3, 4])
    _, axes, _ = tree.draw()
    mask = np.array([True, False, True, False, False])
    marks = tree.annotate.add_node_markers(axes, size=("x", 2, 10), mask=mask)
    np.testing.assert_array_equal(marks.sizes, [2, 6])
    _, _, marks = toytree.mtree([tree, tree]).draw(node_sizes=("x", 2, 10))
    for mark in marks:
        np.testing.assert_array_equal(mark.node_sizes, [2, 4, 6, 8, 10])


@pytest.mark.parametrize("bounds", [[], [2], [2, 8], [8, 2, None]])
def test_figure_replay_mapping_contract(bounds):
    """Verify figure replay mapping contract."""
    from toytree.cli.cli_figure import execute_spec, make_spec

    tree = fixture().set_node_data("x", [0, 1, 2, 3, 4])
    spec = make_spec(tree, {"node_sizes": {"feature": "x", "range": bounds}})
    _, _, replay, _ = execute_spec(spec)
    _, _, direct = tree.draw(node_sizes=("x", *bounds))
    np.testing.assert_array_equal(replay.node_sizes, direct.node_sizes)


@pytest.mark.parametrize(
    "bounds", [[None], [1, None], [1, 2, True], [1, 2, 0, 4], [0, 10**400]]
)
def test_figure_schema_rejects_invalid_mapping(bounds):
    """Verify figure schema rejects invalid mapping."""
    from toytree.cli.cli_figure import make_spec

    with pytest.raises(ValueError):
        make_spec(fixture(), {"node_sizes": {"feature": "dist", "range": bounds}})


@pytest.mark.parametrize(
    "values", [[0.0, 5e-324, 1e308], [-1e308, 1.0, 1e308], [-1.0, 1e-200, 1.0]]
)
def test_identity_extreme_dynamic_range(values):
    """Verify identity extreme dynamic range."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = mapped(values, values[0], values[-1])
    np.testing.assert_array_equal(result, values)


@pytest.mark.parametrize(
    "bounds",
    [
        (1.0, np.nextafter(1.0, 2.0)),
        (np.nextafter(1.0, 2.0), 1.0),
        (-1.0, np.nextafter(-1.0, 0.0)),
    ],
)
def test_adjacent_output_endpoints_are_monotone(bounds):
    """Prevent rounding oscillations in extremely narrow output intervals."""
    data = np.linspace(0, 1, 1001)
    result = mapped(data, *bounds)
    direction = 1 if bounds[0] < bounds[1] else -1
    assert np.all(direction * np.diff(result) >= 0)
    np.testing.assert_array_equal(result, reference(data, *bounds))
