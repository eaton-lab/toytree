"""Strict color semantics and independent numerical references."""

import warnings
from copy import deepcopy
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest
import toyplot.color

import toytree
from toytree.data import get_color_mapped_values as colors
from toytree.data._src.map_colors import _map_color_values
from toytree.utils import ToytreeError


def rgba(values):
    """Expose channels for independent numerical assertions."""
    return np.column_stack([values[c] for c in "rgba"])


@pytest.mark.parametrize(
    "bad", [True, np.bool_(False), 1j, np.inf, -np.inf, [1, 2], {"a": 1}, object()]
)
def test_invalid_observations(bad):
    """Do not reinterpret malformed observations as strings or numbers."""
    for cmap in ["Spectral", "Set2"]:
        with pytest.raises(ToytreeError):
            colors(pd.Series([bad], dtype=object), cmap)


@pytest.mark.parametrize("bad", ["abc", b"abc", {"a": 1}, {1, 2}, [[1, 2]], 2])
def test_invalid_data_shapes(bad):
    """Accept ordered one-dimensional containers only."""
    with pytest.raises(ToytreeError):
        colors(bad)


@pytest.mark.parametrize("bad", [True, 1.0, "1", -1, 2**100])
def test_strict_indices(bad):
    """Reject coerced labels and oversized dense results before allocation."""
    with pytest.raises(ToytreeError):
        colors(pd.Series([1], index=[bad]))


def test_series_order_gaps_nullable_and_duplicates():
    """Nullable numeric values stay quantitative, with sparse placement."""
    result = colors(pd.Series([2, pd.NA, 0], index=[4, 3, 1], dtype="Int64"))
    expected = colors([None, 0, None, None, 2])
    np.testing.assert_array_equal(result, expected)
    with pytest.raises(ToytreeError, match="unique"):
        colors(pd.Series([1, 2], index=[0, 0]))


@pytest.mark.parametrize("key", ["domain_min", "domain_max", "nan_value"])
@pytest.mark.parametrize("bad", [True, "1", np.inf, np.nan, 1j, [], pd.NA])
def test_strict_numeric_controls_even_when_empty(key, bad):
    """Empty input does not bypass numeric validation."""
    with pytest.raises(ToytreeError):
        colors([], **{key: bad})


@pytest.mark.parametrize("bad", [0, 1, None, "false"])
def test_strict_switches(bad):
    """Switches do not coerce truthy values."""
    with pytest.raises(ToytreeError, match="reverse"):
        colors([], reverse=bad)
    tree = toytree.rtree.unittree(3)
    with pytest.raises(ToytreeError, match="tips_only"):
        tree.get_color_mapped_feature("dist", tips_only=bad)


def test_empty_and_missing_domains():
    """Validate maps without inventing domains for absent observations."""
    for cmap in ["Set2", "Blackbody", "Spectral"]:
        assert colors([], cmap).dtype == toyplot.color.dtype
        assert colors([], cmap).shape == (0,)
        assert not colors([None, pd.NA, pd.NaT, np.nan], cmap)["a"].any()
    with pytest.raises(ToytreeError, match="Invalid colormap"):
        colors([], "bad-map")
    with pytest.raises(ToytreeError, match="No color domain"):
        colors([None], nan_value=0)
    np.testing.assert_array_equal(
        colors([None], domain_min=0, domain_max=1, nan_value=0),
        colors([0], domain_min=0, domain_max=1),
    )


def test_numeric_strings_and_numeric_category_sort():
    """Sort string identities lexically and numeric categories numerically."""
    numeric_strings = colors(["1", "2", "10"])
    gradient = toyplot.color.brewer.map("Spectral", domain_min=0, domain_max=1)
    np.testing.assert_array_equal(numeric_strings, gradient.colors([0, 1, 0.5]))
    meta = {}
    _map_color_values([10, 2, 1], "Set2", metadata=meta)
    assert list(meta["categories"]) == [1, 2, 10]
    assert all(isinstance(v, int) for v in meta["categories"])
    for data in [[1, "1"], ["a", 2.0]]:
        with pytest.raises(ToytreeError, match="mix"):
            colors(data)


def test_metadata_order_unused_states_and_probabilities():
    """Respect metadata before inferring types and retain unused categories."""
    series = pd.Series(pd.Categorical([20, 10], categories=[20, 30, 10]))
    meta = {}
    _map_color_values(series, "Set2", metadata=meta)
    assert list(meta["categories"]) == [20, 30, 10]
    assert len(meta["category_colors"]) == 3
    probabilities = pd.Series([(0.2, 0.8), None])
    probabilities.attrs["metadata"] = {
        "type": "probabilities",
        "state_labels": ["a", "b"],
    }
    with pytest.raises(ToytreeError, match="pie markers"):
        colors(probabilities)
    assert len(colors([0.2, None])) == 2
    series.attrs["metadata"] = {"type": "categorical", "state_labels": [10, 20]}
    meta = {}
    _map_color_values(series, metadata=meta)
    assert list(meta["categories"]) == [10, 20]


@pytest.mark.parametrize("bounds", [(1, 1), (2, 0)])
def test_ordered_domains(bounds):
    """Reject explicit or configured degenerate/reversed domains."""
    with pytest.raises(ToytreeError, match="increasing"):
        colors([1], domain_min=bounds[0], domain_max=bounds[1])
    cmap = toyplot.color.LinearMap(domain_min=bounds[0], domain_max=bounds[1])
    with pytest.raises(ToytreeError, match="increasing"):
        colors([], cmap)


def test_constant_midpoint_clipping_and_partial_domains():
    """Automatic constants use midpoint; fixed domains retain quantitative meaning."""
    mid = colors([0, 0.5, 1])[1]
    np.testing.assert_array_equal(colors([7, 7]), np.array([mid, mid]))
    np.testing.assert_array_equal(
        colors([1, 2, 3], domain_min=0), colors([1, 2, 3], domain_min=0, domain_max=3)
    )
    np.testing.assert_array_equal(
        colors([-1, 0, 1, 2], domain_min=0, domain_max=1), colors([0, 0, 1, 1])
    )
    with pytest.raises(ToytreeError, match="increasing"):
        colors([1], domain_min=1)


@pytest.mark.parametrize(
    "cmap",
    [
        lambda: "Spectral",
        lambda: "Blackbody",
        lambda: toyplot.color.LinearMap(
            toyplot.color.Palette(["red", "blue"]), stops=[0, 1]
        ),
        lambda: toyplot.color.DivergingMap(),
        lambda: toyplot.color.Palette(["red", "blue", "green"]),
        lambda: toyplot.color.CategoricalMap(
            toyplot.color.Palette(["red", "blue", "green"])
        ),
    ],
)
def test_reverse_and_copy(cmap):
    """Every supported map route reverses without changing caller-owned objects."""
    obj = cmap()
    before = deepcopy(vars(obj)) if not isinstance(obj, str) else None
    first = colors([0, 0.5, 1], obj)
    second = colors([0, 0.5, 1], obj, reverse=np.bool_(True))
    np.testing.assert_allclose(rgba(second), rgba(first[::-1]), atol=1e-14)
    if before is not None:
        if hasattr(obj, "domain"):
            assert obj.domain.min == before["_domain"].min
            assert obj.domain.max == before["_domain"].max
        np.testing.assert_array_equal(colors([0, 0.5, 1], obj), first)


def test_custom_stops_center_and_argument_precedence():
    """Preserve a custom curve and center when overriding a copied domain."""
    cmap = toyplot.color.LinearMap(
        toyplot.color.Palette(["red", "yellow", "blue"]),
        stops=[0, 0.2, 1],
        center=0,
        domain_min=-5,
        domain_max=10,
    )
    values = [-5, -1, 0, 1, 10]
    np.testing.assert_allclose(
        rgba(colors(values, cmap)), rgba(cmap.colors(values)), atol=1e-14
    )
    meta = {}
    _map_color_values(values, cmap, domain_min=-10, metadata=meta)
    assert (meta["colormap"].domain.min, meta["colormap"].domain.max) == (-10, 10)
    assert (cmap.domain.min, cmap.domain.max, cmap._center) == (-5, 10, 0)
    with pytest.raises(ToytreeError, match="center"):
        colors([1, 2], cmap, domain_min=1, domain_max=2)


@pytest.mark.parametrize(
    "cmap",
    [
        ["red", "blue"],
        toyplot.color.Palette(["red", "blue"]),
        toyplot.color.CategoricalMap(toyplot.color.Palette(["red", "blue"])),
    ],
)
def test_palette_capacity(cmap):
    """Missing values never add a transparent category or trigger wrapping."""
    with pytest.raises(ToytreeError, match="more unique values"):
        colors(list("abc"), cmap)
    assert colors(["a", None, "b"], cmap)[1]["a"] == 0
    series = pd.Series(["a"])
    series.attrs["metadata"] = {"state_labels": ["a", "b", "c"], "type": "categorical"}
    with pytest.raises(ToytreeError):
        colors(series, cmap)


@pytest.mark.parametrize("bad", [-1, 3, 0.5, 1.0, True])
def test_categorical_replacement(bad):
    """Missing replacements require an actual, in-range category index."""
    with pytest.raises(ToytreeError):
        colors(["a", None, "b"], "Set2", nan_value=bad)


def test_categorical_domains_and_replacement():
    """Category colors carry identity rather than numerical domain bounds."""
    with pytest.raises(ToytreeError, match="categorical"):
        colors(["a", "b"], domain_min=0)
    mapped = colors(["a", None, "b"], "Set2", nan_value=1)
    assert mapped[1] == mapped[2]


@pytest.mark.parametrize(
    "values",
    [
        [-1e308, 0.0, 1e308],
        [2**60, 2**60 + 1, 2**60 + 2],
        [2**1100, 2**1100 + 1, 2**1100 + 2],
        [0.0, 5e-324, 1e-323],
        [1.0, np.nextafter(1.0, 2.0), np.nextafter(np.nextafter(1.0, 2.0), 2.0)],
        [2**60, float(2**60), 2**60 + 1],
    ],
)
def test_exact_reference(values):
    """Normalize independently with exact arithmetic before applying the color curve."""
    fractions = [
        Fraction(int(v)) if isinstance(v, int) else Fraction(float(v)) for v in values
    ]
    lo, hi = min(fractions), max(fractions)
    positions = [float((v - lo) / (hi - lo)) for v in fractions]
    reference = toyplot.color.brewer.map("Spectral", domain_min=0, domain_max=1).colors(
        positions
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        result = colors(values)
    np.testing.assert_allclose(rgba(result), rgba(reference), rtol=0, atol=2e-15)


def test_raw_features_metadata_and_roundtrip():
    """Preserve sparse large integers, state ordering, and exact input data."""
    tree = toytree.tree("(a:1,b:2,c:3);")
    tree[0].x, tree[2].x = 2**60, 2**60 + 1
    before = tree.write(features=["x"], include_metadata=True)
    result = tree.get_color_mapped_feature("x")
    np.testing.assert_array_equal(result, colors([2**60, None, 2**60 + 1, None]))
    restored = toytree.tree(before)
    np.testing.assert_array_equal(result, restored.get_color_mapped_feature("x"))
    assert tree.write(features=["x"], include_metadata=True) == before
    np.testing.assert_array_equal(
        result, toytree.data.get_color_mapped_feature(tree, "x")
    )


def test_exact_numeric_category_identity_and_empty_replacement():
    """Numeric category comparisons never round a neighboring large integer."""
    values = [2**60 + 1, np.float64(2**60), 2**60 + 2]
    metadata = {}
    actual = _map_color_values(values, "Set2", metadata=metadata)
    assert len(metadata["categories"]) == 3
    expected = colors([1, 0, 2], "Set2")
    np.testing.assert_array_equal(actual, expected)
    assert colors([], nan_value=0).shape == (0,)


def test_invalid_palette_channels_and_configured_controls():
    """Reject invalid reusable maps even before any observations are mapped."""
    palette = toyplot.color.Palette(["red", "blue"])
    palette._colors["r"][0] = np.nan
    with pytest.raises(ToytreeError, match="RGBA"):
        colors([], palette)
    for bound in [True, np.inf, "0"]:
        cmap = toyplot.color.LinearMap(domain_min=bound, domain_max=2)
        with pytest.raises(ToytreeError, match="finite real"):
            colors([], cmap)


def test_pandas_float_categories_and_invalid_unused_states():
    """Pandas category identities retain real values without scientific metadata."""
    data = pd.Series(pd.Categorical([1.5, 0.5], categories=[1.5, 2.5, 0.5]))
    metadata = {}
    actual = _map_color_values(data, "Set2", metadata=metadata)
    assert list(metadata["categories"]) == [1.5, 2.5, 0.5]
    np.testing.assert_array_equal(actual, metadata["category_colors"][[0, 2]])
    assert colors(pd.Series(pd.Categorical([])), "Set2").shape == (0,)
    for unused in [True, 1j, np.inf, (1, 2)]:
        bad = pd.Series(pd.Categorical(["a"], categories=["a", unused]))
        with pytest.raises(ToytreeError):
            colors(bad)


@pytest.mark.parametrize("low, high", [(1, 1), (1, -1), (True, 3), ("0", 3)])
def test_category_sampling_validates_configured_continuous_map(low, high):
    """Discrete sampling does not bypass validation of a configured curve."""
    cmap = toyplot.color.LinearMap(domain_min=low, domain_max=high)
    with pytest.raises(ToytreeError):
        colors(["a", "b"], cmap)
