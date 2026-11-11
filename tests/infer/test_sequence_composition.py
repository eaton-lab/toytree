"""Independent checks of composition corrections and fractional observations."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from toytree.infer import sequence_distance_matrix as seq
from toytree.infer.src.distance.sequence_distance import _PAIR_COUNTS, _SYMBOLS
from toytree.utils import ToytreeError

BASES = dict(
    zip(
        "ACGTRYSWKMBDHV",
        [
            "A",
            "C",
            "G",
            "T",
            "AG",
            "CT",
            "CG",
            "AT",
            "GT",
            "AC",
            "CGT",
            "AGT",
            "ACT",
            "ACG",
        ],
    )
)


@pytest.mark.parametrize("left,right", product(BASES, repeat=2))
def test_all_symbol_pairs(left, right):
    """Compare every code pair with explicit independent base draws."""
    expected = np.zeros(4)
    for a, b in product(BASES[left], BASES[right]):
        kind = (
            0
            if a == b
            else 1
            if {a, b} == {"A", "G"}
            else 2
            if {a, b} == {"C", "T"}
            else 3
        )
        expected[kind] += 1 / (len(BASES[left]) * len(BASES[right]))
    np.testing.assert_allclose(
        _PAIR_COUNTS[_SYMBOLS.index(left), _SYMBOLS.index(right)], expected
    )
    actual = seq({"a": left, "b": right}, ambiguity="fractional", full=True)
    assert actual["distances"].iloc[0, 1] == pytest.approx(1 - expected[0])
    assert actual["n_ambiguous_sites"].iloc[0, 1] == int(
        len(BASES[left]) + len(BASES[right]) > 2
    )
    assert actual["distances"].iloc[0, 0] == 0


@pytest.mark.parametrize("symbol", "N?-.")
@pytest.mark.parametrize("ambiguity", ["missing", "fractional"])
def test_fully_missing(symbol, ambiguity):
    """Keep fully unknown symbols excluded under both policies."""
    with pytest.warns(UserWarning, match="1 invalid"):
        result = seq(
            {"a": symbol, "b": "R"}, ambiguity=ambiguity, on_invalid="nan", full=True
        )
    assert result["invalid_pairs"].reason.tolist() == ["no_comparable_sites"]
    assert result["n_sites"].iloc[0, 1] == 0


def test_enumeration_and_deletion():
    """Compare accumulated mismatches to enumeration and deletion counts."""
    left, right = "ARY", "GMC"
    distances = []
    for a in product(*(BASES[x] for x in left)):
        for b in product(*(BASES[x] for x in right)):
            distances.append(sum(x != y for x, y in zip(a, b)) / 3)
    result = seq({"a": left, "b": right}, ambiguity="fractional")
    assert result.iloc[0, 1] == pytest.approx(np.mean(distances))
    data = {"a": "ARCTN", "b": "AGCTN", "c": "AAC?A"}
    pair = seq(data, ambiguity="fractional", full=True)
    complete = seq(data, ambiguity="fractional", deletion="complete", full=True)
    missing = seq(data, full=True)
    assert pair["n_sites"].loc["a", "b"] == 4
    assert complete["n_sites"].loc["a", "b"] == 3
    assert missing["n_sites"].loc["a", "b"] == 3
    assert pair["distances"].loc["a", "b"] == 0.125


@pytest.mark.parametrize("deletion", ["pairwise", "complete"])
def test_frequency_policies(deletion):
    """Independently pool eligible fractional base observations."""
    data = {"a": "AACGTRN", "b": "AGCGTAN", "c": "AACGT?T"}
    result = seq(
        data, model="F81", ambiguity="fractional", deletion=deletion, full=True
    )
    used = result["base_frequencies"].iloc[0, 2:].to_numpy(dtype=float)
    columns = range(5) if deletion == "complete" else range(7)
    observations = [
        BASES[s[k]] for s in data.values() for k in columns if s[k] in BASES
    ]
    expected = [
        sum(b in chars and 1 / len(chars) or 0 for chars in observations)
        / len(observations)
        for b in "ACGT"
    ]
    np.testing.assert_allclose(used, expected)
    assert result["frequency_source"] == "alignment"


@pytest.mark.parametrize("frequency", ["pairwise", [0.4, 0.1, 0.2, 0.3]])
def test_pair_independence_and_permutation(frequency):
    """Verify unrelated rows and row order cannot alter pair corrections."""
    data = {"a": "AAACCGTT", "b": "AAACCGTC", "c": "AACCCGTT"}
    result = seq(data, model="TN93", base_frequencies=frequency, full=True)
    pair = seq(
        {k: data[k] for k in ("a", "b")}, model="TN93", base_frequencies=frequency
    )
    assert result["distances"].loc["a", "b"] == pair.loc["a", "b"]
    reordered = seq(
        dict(reversed(list(data.items()))), model="TN93", base_frequencies=frequency
    )
    np.testing.assert_allclose(
        result["distances"], reordered.loc[list(data), list(data)]
    )
    np.testing.assert_allclose(result["distances"], result["distances"].T)


@pytest.mark.parametrize("model", ["F81", "TN93"])
def test_supplied_and_reductions(model):
    """Check nested models and supplied frequency representations."""
    data = {"a": "ACGT" * 10, "b": "GTGT" + "ACGT" * 9}
    equal = seq(data, model=model, base_frequencies=[0.25] * 4)
    simple = seq(data, model="JC69" if model == "F81" else "K80")
    np.testing.assert_allclose(equal, simple)
    vector = [0.4, 0.1, 0.2, 0.3]
    mapping = dict(zip("ACGT", vector))
    np.testing.assert_array_equal(
        seq(data, model=model, base_frequencies=vector),
        seq(data, model=model, base_frequencies=mapping),
    )
    assert vector == [0.4, 0.1, 0.2, 0.3]
    assert data["a"] == "ACGT" * 10


@pytest.mark.parametrize(
    "freq",
    [
        [1, 2, 3, 4],
        [-0.1, 0.3, 0.4, 0.4],
        [np.nan, 0.2, 0.3, 0.5],
        [np.inf, 0, 0, 0],
        [0.5, 0.5],
        {"A": 0.5, "C": 0.5},
        "alignment",
        [0.25 + 0j] * 4,
        [".25"] * 4,
    ],
)
def test_invalid_supplied(freq):
    """Reject malformed proportions even with permissive pair failures."""
    with pytest.raises(ToytreeError):
        seq(
            {"a": "ACGT", "b": "ACGT"},
            model="F81",
            base_frequencies=freq,
            on_invalid="nan",
        )


@pytest.mark.parametrize("model", ["p", "JC69", "K80"])
def test_unused_frequency_rejected(model):
    """Do not silently ignore unused arguments."""
    with pytest.raises(ToytreeError, match="only"):
        seq({"a": "ACGT", "b": "ACGT"}, model=model, base_frequencies="pairwise")


@pytest.mark.parametrize(
    "model,data,reason",
    [
        ("F81", {"a": "AAAA", "b": "AAAA"}, "invalid_F81_frequencies"),
        ("TN93", {"a": "ACAC", "b": "ACAC"}, "invalid_TN93_frequencies"),
        ("F81", {"a": "AAAA", "b": "CCCC"}, "saturated_F81"),
        ("TN93", {"a": "ACGT", "b": "GTAC"}, "saturated_TN93"),
    ],
)
def test_domains(model, data, reason):
    """Report frequency and saturation failures explicitly."""
    with pytest.raises(ToytreeError, match=reason):
        seq(data, model=model)
    with pytest.warns(UserWarning):
        result = seq(data, model=model, on_invalid="nan", full=True)
    assert result["invalid_pairs"].reason.tolist() == [reason]


def test_ape_composition_fixtures():
    """Compare versioned independent F81 and TN93 numerical references."""
    reference = json.loads(
        (
            Path(__file__).parents[2]
            / "validation/sequence_distance_fit/composition_references.json"
        ).read_text()
    )
    for case in reference["cases"]:
        actual = seq(
            reference["alignment"],
            model=case["model"],
            deletion=case["deletion"],
            base_frequencies=reference["base_frequencies"],
        )
        np.testing.assert_allclose(actual, case["distances"], rtol=1e-12, atol=1e-14)


def test_pairwise_frequency_values_and_readonly_input():
    """Recover the exact pooled composition while retaining source data."""
    data = np.array([list("aRCGTN"), list("AACGT?"), list("TACGTA")])
    original = data.copy()
    data.flags.writeable = False
    result = seq(
        data,
        model="F81",
        ambiguity="fractional",
        base_frequencies="pairwise",
        full=True,
    )
    np.testing.assert_allclose(
        result["base_frequencies"].iloc[0, 2:].to_numpy(dtype=float),
        [0.35, 0.2, 0.25, 0.2],
    )
    np.testing.assert_array_equal(data, original)
    assert result["n_sites"].iloc[0, 1] == 5
    default = seq(data, full=True)
    assert default["base_frequencies"] is None
    assert default["frequency_source"] is None
    assert default["ambiguity"] == "missing"


def test_frequency_tolerance_and_empty_empirical():
    """Canonicalize only numerical noise and explain empty comparisons."""
    result = seq(
        {"a": "ACGT", "b": "ACGT"},
        model="F81",
        base_frequencies=[0.25, 0.25, 0.25, 0.25 + 1e-13],
        full=True,
    )
    assert result["base_frequencies"].iloc[0, 2:].sum() == pytest.approx(1)
    with pytest.warns(UserWarning, match="3 invalid"):
        result = seq(
            {"a": "NN", "b": "??", "c": "--"}, model="F81", on_invalid="nan", full=True
        )
    assert result["base_frequencies"].iloc[:, 2:].isna().all().all()
    assert result["invalid_pairs"].reason.tolist() == ["no_comparable_sites"] * 3
    with pytest.raises(ToytreeError, match="ambiguity"):
        seq({"a": "AA", "b": "AA"}, ambiguity="impute")


def test_tiny_positive_frequencies_identical_sequences():
    """Avoid undefined intermediate ratios for an exactly zero distance."""
    tiny = np.nextafter(0.0, 1.0)
    result = seq(
        {"a": "ACGT", "b": "ACGT"},
        model="TN93",
        base_frequencies=[tiny, 0.5, tiny, 0.5],
    )
    np.testing.assert_array_equal(result, np.zeros((2, 2)))
