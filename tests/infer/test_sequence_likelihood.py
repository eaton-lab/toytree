"""Numerical DNA generators, fixed-model pair likelihoods, and bootstrap checks."""

import json
import warnings
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

import toytree
from toytree.infer import NucleotideModel
from toytree.infer import sequence_distance_matrix_ml as ml
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.distance.sequence_likelihood import _fit_pair, _pair_likelihood
from toytree.utils import ToytreeError

MODELS = ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]


def options(name):
    """Return fixed model parameters shared with the independent R fixture."""
    kwargs = (
        {} if name in ("JC69", "K80") else {"base_frequencies": [0.4, 0.1, 0.2, 0.3]}
    )
    if name in ("K80", "HKY85"):
        kwargs["kappa"] = 3
    elif name == "TN93":
        kwargs["kappa"] = (2, 4)
    elif name == "GTR":
        kwargs["exchangeabilities"] = [1, 2, 3, 4, 5, 6]
    return kwargs


@pytest.mark.parametrize("name", MODELS)
def test_generator_invariants(name):
    """Check matrix properties and independent exponentials across scales."""
    model = NucleotideModel(name, **options(name))
    q, pi = model.q_matrix, model.base_frequencies
    np.testing.assert_allclose(q.sum(axis=1), 0, atol=1e-14)
    np.testing.assert_allclose(pi @ q, 0, atol=1e-14)
    np.testing.assert_allclose(pi[:, None] * q, (pi[:, None] * q).T, atol=1e-14)
    assert -pi @ np.diag(q) == pytest.approx(1)
    for t in [0, 1e-8, 0.01, 0.4, 10, 1000]:
        p = model.transition_matrix(t)
        np.testing.assert_allclose(p, expm(t * q), atol=2e-13)
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-14)
        assert p.min() >= 0
    np.testing.assert_allclose(
        model.transition_matrix(0.2) @ model.transition_matrix(0.3),
        model.transition_matrix(0.5),
        atol=1e-14,
    )
    q[:] = 5
    pi[:] = 0
    assert model.q_matrix[0, 0] < 0
    assert model.base_frequencies.sum() == pytest.approx(1)


def test_model_reductions():
    """Compare nested model generators rather than just method names."""
    equal = [0.25] * 4
    jc = NucleotideModel().q_matrix
    for model, kwargs in [
        ("K80", {"kappa": 1}),
        ("F81", {"base_frequencies": equal}),
        ("HKY85", {"base_frequencies": equal, "kappa": 1}),
        ("TN93", {"base_frequencies": equal, "kappa": (1, 1)}),
        ("GTR", {"base_frequencies": equal, "exchangeabilities": [1] * 6}),
    ]:
        np.testing.assert_allclose(NucleotideModel(model, **kwargs).q_matrix, jc)
    pi = [0.4, 0.1, 0.2, 0.3]
    hky = NucleotideModel("HKY85", base_frequencies=pi, kappa=3)
    tn = NucleotideModel("TN93", base_frequencies=pi, kappa=(3, 3))
    gtr = NucleotideModel(
        "GTR", base_frequencies=pi, exchangeabilities=[1, 3, 1, 1, 3, 1]
    )
    np.testing.assert_allclose(hky.q_matrix, tn.q_matrix)
    np.testing.assert_allclose(hky.q_matrix, gtr.q_matrix)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"model": "other"},
        {"model": "HKY85"},
        {"model": "GTR", "base_frequencies": [0.25] * 4},
        {"kappa": 2},
        {"base_frequencies": [0.25] * 4},
        {"exchangeabilities": [1] * 6},
        {"model": "K80", "kappa": 0},
        {"model": "K80", "kappa": True},
        {"model": "TN93", "base_frequencies": [0.25] * 4, "kappa": 3},
        {"model": "F81", "base_frequencies": [1, 0, 0, 0]},
        {
            "model": "GTR",
            "base_frequencies": [0.25] * 4,
            "exchangeabilities": [1, 2, 3, 4, 5, np.nan],
        },
    ],
)
def test_invalid_models(kwargs):
    """Reject malformed and unused model options."""
    with pytest.raises(ToytreeError):
        NucleotideModel(**kwargs)


@pytest.mark.parametrize("distance", [-1, np.nan, np.inf, True, "1", complex(1)])
def test_invalid_transition_distance(distance):
    """Do not accept negative or nonnumeric branch lengths."""
    with pytest.raises(ToytreeError):
        NucleotideModel().transition_matrix(distance)


@pytest.mark.parametrize("mismatches", [0, 1, 10, 50, 70])
def test_jc69_analytic_distance(mismatches):
    """Recover JC69's known maximum for an unambiguous pair."""
    a = "A" * 100
    b = "C" * mismatches + "A" * (100 - mismatches)
    result = ml({"a": a, "b": b}, full=True)
    expected = -0.75 * np.log1p(-4 * mismatches / 300)
    assert result["distances"].iloc[0, 1] == pytest.approx(expected, abs=2e-7)
    assert result["pair_diagnostics"].converged.all()


@pytest.mark.parametrize("name", MODELS)
def test_exact_expected_pair_recovery(name):
    """Recover generating distance from independently exponentiated pair weights."""
    model = NucleotideModel(name, **options(name))
    # Large integer frequencies approximate the exact joint distribution.
    t = 0.37
    counts = np.rint(
        (model.base_frequencies[:, None] * expm(t * model.q_matrix)) * 500000
    ).astype(int)
    a, b = [], []
    for i, j in product(range(4), repeat=2):
        a.extend([i] * counts[i, j])
        b.extend([j] * counts[i, j])
    result = _fit_pair(_pair_likelihood(model, np.array(a), np.array(b)), 10)
    assert result[0] == pytest.approx(t, abs=2e-5)


@pytest.mark.parametrize("name", MODELS)
def test_ambiguity_objective_enumeration(name):
    """Sum compatible joint probabilities independently of spectral compression."""
    codes, labels = _alignment({"a": "ARBYT", "b": "GMDCT"}, "fractional")
    model = NucleotideModel(name, **options(name))
    objective = _pair_likelihood(model, *codes)
    left = ["A", "AG", "CGT", "CT", "T"]
    right = ["G", "AC", "AGT", "C", "T"]
    for t in [0.00001, 0.1, 1.3, 4.0]:
        joint = model.base_frequencies[:, None] * expm(model.q_matrix * t)
        expected = sum(
            np.log(
                sum(joint["ACGT".index(x), "ACGT".index(y)] for x, y in product(a, b))
            )
            for a, b in zip(left, right)
        )
        assert -5 * objective(t) == pytest.approx(expected, abs=1e-9)
    oracle = minimize_scalar(
        lambda d: -sum(
            np.log(
                sum(
                    (model.base_frequencies[:, None] * expm(model.q_matrix * d))[
                        "ACGT".index(x), "ACGT".index(y)
                    ]
                    for x, y in product(a, b)
                )
            )
            for a, b in zip(left, right)
        ),
        bounds=(0.00001, 10),
        method="bounded",
    )
    result = _fit_pair(objective, 10)
    if np.isfinite(result[0]):
        assert result[0] == pytest.approx(oracle.x, abs=1e-5)


@pytest.mark.parametrize(
    "data,reason",
    [
        ({"a": "N?-.", "b": "ACGT"}, "no_comparable_sites"),
        ({"a": "R" * 10, "b": "M" * 10}, "flat_likelihood"),
        ({"a": "AAAA", "b": "CCCC"}, "upper_boundary"),
    ],
)
def test_invalid_pair_status(data, reason):
    """Separate no information, flat objectives, and boundary estimates."""
    with pytest.raises(ToytreeError, match=reason):
        ml(data)
    with pytest.warns(UserWarning, match="1 invalid"):
        result = ml(data, on_invalid="nan", full=True)
    assert result["invalid_pairs"].reason.tolist() == [reason]
    assert np.isnan(result["distances"].iloc[0, 1])
    assert not result["pair_diagnostics"].converged.any()


def test_ambiguity_is_not_fractional_distance():
    """Compatible ambiguous observations may be maximized at zero distance."""
    data = {"a": "RACGT", "b": "RACGT"}
    likelihood = ml(data, full=True)
    fractional = toytree.infer.sequence_distance_matrix(data, ambiguity="fractional")
    assert likelihood["distances"].iloc[0, 1] == 0
    assert fractional.iloc[0, 1] == 0.1
    assert likelihood["n_ambiguous_sites"].iloc[0, 1] == 1


def test_deletion_frequencies_and_immutability():
    """Check retained columns, estimated composition, and reordered rows."""
    original = pd.DataFrame(
        [list("AACGTRN"), list("AGCGTAN"), list("AACGT?T")], index=["a", "b", "c"]
    )
    snapshot = original.copy(deep=True)
    result = ml(original, model="HKY85", deletion="complete", full=True)
    assert result["n_sites"].iloc[0, 1] == 5
    np.testing.assert_allclose(
        result["base_frequencies"].iloc[0, 2:].to_numpy(dtype=float),
        [5 / 15, 3 / 15, 4 / 15, 3 / 15],
    )
    reordered = ml(original.iloc[::-1], model="HKY85", deletion="complete")
    np.testing.assert_allclose(
        result["distances"], reordered.loc[original.index, original.index], atol=1e-10
    )
    pd.testing.assert_frame_equal(original, snapshot)
    pair = ml(original.iloc[:2], model="HKY85", base_frequencies="pairwise")
    allrows = ml(original, model="HKY85", base_frequencies="pairwise")
    assert pair.iloc[0, 1] == pytest.approx(allrows.iloc[0, 1], abs=1e-12)
    with pytest.raises(ToytreeError, match="invalid_base_frequencies"):
        ml({"a": "AAAA", "b": "AAAA"}, model="HKY85")


def test_ape_phangorn_reference():
    """Match independent phangorn likelihood and R-optimized path lengths."""
    ref = json.loads(
        (
            Path(__file__).parents[2] / "validation/sequence_likelihood/references.json"
        ).read_text()
    )
    cache = {}
    for case in ref["cases"]:
        key = (case["model"], case["ambiguity"], case["deletion"])
        if key not in cache:
            cache[key] = ml(
                ref["alignment"],
                model=key[0],
                ambiguity=key[1],
                deletion=key[2],
                full=True,
                **options(key[0]),
            )
        result = cache[key]
        pair = (case["taxon1"], case["taxon2"])
        assert result["distances"].loc[pair] == pytest.approx(
            case["distance"], abs=2e-7
        )
        diagnostic = (
            result["pair_diagnostics"].set_index(["taxon1", "taxon2"]).loc[pair]
        )
        assert diagnostic.log_likelihood == pytest.approx(
            case["log_likelihood"], abs=2e-8
        )
        assert result["n_sites"].loc[pair] == case["n_sites"]


@pytest.mark.parametrize(
    "kwargs",
    [
        {"ambiguity": "fractional"},
        {"deletion": "all"},
        {"on_invalid": "ignore"},
        {"full": 1},
        {"max_distance": 0},
        {"max_distance": np.inf},
        {"max_distance": True},
    ],
)
def test_invalid_ml_options(kwargs):
    """Reject invalid public options before optimizing pairs."""
    with pytest.raises(ToytreeError):
        ml({"a": "ACGT", "b": "ACGT"}, **kwargs)


def test_optimizer_failure(monkeypatch):
    """Do not accept an unsuccessful numerical optimization."""
    from types import SimpleNamespace

    import toytree.infer.src.distance.sequence_likelihood as module

    monkeypatch.setattr(
        module,
        "minimize_scalar",
        lambda *a, **k: SimpleNamespace(nfev=3, success=False, fun=1),
    )
    with pytest.raises(ToytreeError, match="optimizer_failure"):
        ml({"a": "AAAA", "b": "AAAC"})


BOOT = {
    "a": "AAAACCCCGGGGTTTT",
    "b": "AAGACCCCGGGGTTTT",
    "c": "AAAACCTCGGAGTTTT",
    "d": "AAAACCTCGGAGTTAT",
}


def test_bootstrap_reproducible_and_independent_draws():
    """Recreate seeded column draws manually and check consensus split counts."""
    before = dict(BOOT)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = toytree.infer.bootstrap_distance_tree(BOOT, nreplicates=12, seed=8)
    rng = np.random.default_rng(8)
    manual = []
    for _ in range(12):
        cols = rng.integers(0, 16, 16)
        sample = {
            name: "".join(sequence[x] for x in cols) for name, sequence in BOOT.items()
        }
        matrix = toytree.infer.sequence_distance_matrix(sample)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            manual.append(toytree.infer.matrix_to_bionj(matrix))
    assert result["n_successful"] == 12
    for actual, expected in zip(result["trees"], manual):
        assert actual.get_topology_id() == expected.get_topology_id()
        np.testing.assert_allclose(
            [n.dist for n in actual],
            [n.dist for n in expected],
        )
    all_tips = frozenset(BOOT)

    def canonical(side):
        other = all_tips - side
        return min(tuple(sorted(side)), tuple(sorted(other)), key=lambda x: (len(x), x))

    sampled_splits = [
        {canonical(frozenset(side)) for side, _ in t.iter_bipartitions()}
        for t in manual
    ]
    for node in result["consensus"][result["consensus"].ntips : -1]:
        side = frozenset(n.name for n in node.iter_leaves())
        count = sum(canonical(side) in splits for splits in sampled_splits)
        assert node.support == pytest.approx(count / 12)
    assert BOOT == before
    assert result["support_denominator"] == 12
    assert not result["support_conditional_on_success"]
    assert all(n.dist == 1 for n in result["consensus"][:-1])


def test_bootstrap_records_partial_and_total_failure():
    """Keep one record per draw, never replace failed resamples."""
    data = {"a": "ACGT", "b": "ACGN", "c": "ANGT"}
    with pytest.warns(UserWarning):
        result = toytree.infer.bootstrap_distance_tree(
            data, nreplicates=100, seed=2, on_failure="report"
        )
    assert 0 < result["n_failed"] < 100
    assert len(result["replicates"]) == 100
    assert result["support_denominator"] == result["n_successful"]
    assert result["support_conditional_on_success"]
    assert (
        result["replicates"]
        .loc[~result["replicates"].success, "error"]
        .str.contains("no_comparable_sites")
        .all()
    )
    with pytest.raises(ToytreeError, match="bootstrap replicates failed"):
        toytree.infer.bootstrap_distance_tree(data, nreplicates=100, seed=2)
    with pytest.warns(UserWarning):
        empty = toytree.infer.bootstrap_distance_tree(
            {"a": "N", "b": "N", "c": "N"}, nreplicates=3, on_failure="report"
        )
    assert empty["consensus"] is None and empty["trees"] == []
    assert empty["n_failed"] == 3


@pytest.mark.parametrize("method", ["nj", "bionj"])
def test_bootstrap_likelihood(method):
    """Run the ML-to-tree bootstrap without hiding negative branches."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = toytree.infer.bootstrap_distance_tree(
            BOOT, nreplicates=3, seed=4, method=method, distance_method="likelihood"
        )
    assert result["n_successful"] == 3
    assert result["replicates"].negative_edges.tolist() == [
        sum(n.dist < 0 for n in t[:-1]) for t in result["trees"]
    ]


@pytest.mark.parametrize(
    "kwargs",
    [
        {"nreplicates": 0},
        {"nreplicates": True},
        {"method": "upgma"},
        {"distance_method": "ml"},
        {"min_freq": 2},
        {"distance_kwargs": {"full": True}},
        {"distance_kwargs": {"model": "invalid"}},
        {"on_failure": "ignore"},
    ],
)
def test_bootstrap_invalid_options(kwargs):
    """Reject configuration errors instead of counting them as failed draws."""
    with pytest.raises(ToytreeError):
        toytree.infer.bootstrap_distance_tree(BOOT, **kwargs)


@pytest.mark.parametrize("name", MODELS)
def test_every_ambiguous_pair_probability(name):
    """Check all usable symbol pairs, including high-index triple-base codes."""
    bases = [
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
    ]
    # Mirror public int8 encoding to catch overflow in compressed pair indices.
    model = NucleotideModel(name, **options(name))
    joint = model.base_frequencies[:, None] * expm(0.23 * model.q_matrix)
    for i, j in product(range(len(bases)), repeat=2):
        obj = _pair_likelihood(
            model, np.array([i], dtype=np.int8), np.array([j], dtype=np.int8)
        )
        expected = sum(
            joint["ACGT".index(a), "ACGT".index(b)]
            for a, b in product(bases[i], bases[j])
        )
        assert np.exp(-obj(0.23)) == pytest.approx(expected, abs=1e-13)


@pytest.mark.parametrize("scale", [1e-200, 1e200])
def test_exchangeability_scale_invariance(scale):
    """Normalize huge and tiny common rate scales without changing the model."""
    params = options("GTR")
    original = NucleotideModel("GTR", **params)
    params["exchangeabilities"] = np.array(params["exchangeabilities"]) * scale
    changed = NucleotideModel("GTR", **params)
    np.testing.assert_allclose(changed.q_matrix, original.q_matrix, atol=1e-14)


def test_bootstrap_signed_edges_retained():
    """Preserve negative estimates in trees while summarizing their topologies."""
    with pytest.warns(UserWarning, match="negative edges"):
        result = toytree.infer.bootstrap_distance_tree(BOOT, nreplicates=12, seed=8)
    negative = [sum(n.dist < 0 for n in t[:-1]) for t in result["trees"]]
    assert sum(negative) > 0
    assert negative == result["replicates"].negative_edges.tolist()
    assert result["n_failed"] == 0
    assert all(n.dist >= 0 for n in result["consensus"])
    assert not any(
        feature.startswith("dist_") for feature in result["consensus"].features
    )


def test_search_ceiling_is_not_a_fitted_distance():
    """A deliberately small bound must be reported, never returned as a fit."""
    with pytest.warns(UserWarning, match="upper_boundary"):
        result = ml(
            {"a": "AAAA", "b": "AAAC"}, max_distance=0.01, on_invalid="nan", full=True
        )
    assert np.isnan(result["distances"].iloc[0, 1])
    assert result["pair_diagnostics"].status.tolist() == ["upper_boundary"]
    assert result["pair_diagnostics"].candidate_distance.iloc[0] == 0.01
