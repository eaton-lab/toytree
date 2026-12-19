"""Independent pruning, optimization, and batched simulation checks."""

import itertools
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

import toytree
from toytree.infer import (
    NucleotideModel,
)
from toytree.infer import (
    fit_sequence_tree as fit,
)
from toytree.infer import (
    sequence_tree_loglikelihood as likelihood,
)
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.pcm import simulate_sequence_alignment as simulate
from toytree.utils import ToytreeError


def model_for(name):
    """Check model for."""
    kwargs = (
        {} if name in ("JC69", "K80") else {"base_frequencies": [0.4, 0.1, 0.2, 0.3]}
    )
    if name in ("K80", "HKY85"):
        kwargs["kappa"] = 3
    if name == "TN93":
        kwargs["kappa"] = (2, 4)
    if name == "GTR":
        kwargs["exchangeabilities"] = [1, 2, 3, 4, 5, 6]
    return NucleotideModel(name, **kwargs)


def brute(tree, alignment, model):
    """Sum probabilities over ALL node states, without pruning or compression."""
    codes = {
        "A": {0},
        "C": {1},
        "G": {2},
        "T": {3},
        "R": {0, 2},
        "Y": {1, 3},
        "N": set(range(4)),
        "-": set(range(4)),
    }
    transitions = {n.idx: expm(model.q_matrix * n.dist) for n in tree[:-1]}
    values = []
    for col in range(len(next(iter(alignment.values())))):
        total = 0.0
        for states in itertools.product(range(4), repeat=tree.nnodes):
            if any(
                states[n.idx] not in codes[alignment[n.name][col]]
                for n in tree[: tree.ntips]
            ):
                continue
            p = model.base_frequencies[states[-1]]
            for n in tree[:-1]:
                p *= transitions[n.idx][states[n.up.idx], states[n.idx]]
            total += p
        values.append(np.log(total) if total else -np.inf)
    return values


@pytest.mark.parametrize("name", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "newick", ["((a:.1,b:.2):.3,c:.1):2;", "(a:.1,b:.2,c:.3):4;", "((a:.1):.2,b:.3);"]
)
def test_brute_force(name, newick):
    """Check brute force."""
    tree = toytree.tree(newick)
    model = model_for(name)
    aln = {
        n: s
        for n, s in zip(["a", "b", "c"], ["ARNA-", "GYNGA", "CNNCT"])
        if n in tree.get_tip_labels()
    }
    result = likelihood(tree, aln, model=model, full=True)
    np.testing.assert_allclose(
        result["site_log_likelihoods"], brute(tree, aln, model), atol=1e-12
    )
    assert result["log_likelihood"] == pytest.approx(
        sum(result["site_log_likelihoods"])
    )


def test_patterns_order_missing_and_impossible():
    """Check patterns order missing and impossible."""
    t = toytree.tree("(a:0,b:0,c:0);")
    r = likelihood(t, {"c": "ANAA", "b": "ANAC", "a": "ANAA"}, full=True)
    assert r["n_patterns"] == 3
    assert r["site_log_likelihoods"].iloc[1] == 0
    assert r["site_log_likelihoods"].iloc[-1] == -np.inf
    assert r["log_likelihood"] == -np.inf
    t = toytree.tree("a;")
    assert likelihood(t, {"a": "RN-"}) == pytest.approx(np.log(0.5))
    assert likelihood(t, {"a": "RN-"}, ambiguity="missing") == 0


@pytest.mark.parametrize("name", ["JC69", "HKY85", "GTR"])
def test_gradient_and_rerooting(name):
    """Check gradient and rerooting."""
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
    model = model_for(name)
    alignment = simulate(tree, 300, seed=52, model=model, return_type="dict")
    alignment["a"] = alignment["a"][:10] + "RNY-" + alignment["a"][14:]
    context = _SequencePruning(tree, alignment, model, "likelihood")
    x = np.array([n.dist for n in tree])
    site, g = context.evaluate(x, True)
    for idx in range(tree.nnodes - 1):
        a, b = x.copy(), x.copy()
        a[idx] -= 1e-6
        b[idx] += 1e-6
        fd = context.counts @ (context.evaluate(b)[0] - context.evaluate(a)[0]) / 2e-6
        assert g[idx] == pytest.approx(fd, abs=2e-6)
    for tip in tree.get_tip_labels():
        rerooted = tree.root(tip)
        assert likelihood(rerooted, alignment, model=model) == pytest.approx(
            context.counts @ site, abs=1e-9
        )


def test_scaling_polytomy():
    """Check scaling polytomy."""
    t = toytree.tree("(" + ",".join(f"t{i}:.001" for i in range(700)) + ");")
    a = {n: ("A" if i % 2 else "G") for i, n in enumerate(t.get_tip_labels())}
    value = likelihood(t, a)
    assert np.isfinite(value) and value < -1000


def test_simulation_reproducibility_and_transition_probabilities():
    """Check simulation reproducibility and transition probabilities."""
    tree = toytree.tree("(a:0,b:.4,c:0):5;")
    model = model_for("GTR")
    old = tree.write()
    out = simulate(tree, 150000, model=model, seed=12, full=True, return_type="dict")
    assert tree.write() == old
    assert out["alignment"] == simulate(tree, 150000, model=model, seed=12, return_type="dict")
    root = out["ancestral_sequences"].loc[tree.treenode.idx, "sequence"]
    assert out["alignment"]["a"] == root == out["alignment"]["c"]
    a = np.array(list(root))
    b = np.array(list(out["alignment"]["b"]))
    expected = expm(model.q_matrix * 0.4)
    for i, base in enumerate("ACGT"):
        assert np.mean(a == base) == pytest.approx(model.base_frequencies[i], abs=0.004)
        for j, target in enumerate("ACGT"):
            assert np.mean(b[a == base] == target) == pytest.approx(
                expected[i, j], abs=0.008
            )


@pytest.mark.parametrize(
    "newick",
    [
        "((a:.1,b:.2):.1,(c:.2,d:.3):.3):2;",
        "(((a:.1):.2,b:.2):.1,c:.3,d:.2):2;",
        "((a:.1,b:.2,c:.3):.5):2;",
    ],
)
def test_fit_preserves_tree_and_improves(newick):
    """Check fit preserves tree and improves."""
    t = toytree.tree(newick)
    t.treenode._dist = 2
    a = simulate(t, 3000, seed=7)
    t = t.set_node_data("custom", {n.idx: n.idx * 3 for n in t})
    old = [
        (n.idx, n.name, n.dist, n.custom, tuple(c.idx for c in n.children)) for n in t
    ]
    r = fit(t, a, full=True)
    assert r["log_likelihood"] >= r["initial_log_likelihood"] - 1e-8
    assert old == [
        (n.idx, n.name, n.dist, n.custom, tuple(c.idx for c in n.children)) for n in t
    ]
    for n, m in zip(t, r["tree"]):
        assert n is not m and n.name == m.name and n.custom == m.custom
        assert [c.idx for c in n.children] == [c.idx for c in m.children]
    assert r["tree"].treenode.dist == 2
    assert (r["edges"].fitted_length >= 0).all()
    for group in r["edges"].dropna(subset=["group"]).groupby("group"):
        sub = group[1]
        np.testing.assert_allclose(sub.fitted_length, sub.allocation * sub.group_length)
    assert (
        r["edges"].loc[~r["edges"].fitted, "original_length"]
        == r["edges"].loc[~r["edges"].fitted, "fitted_length"]
    ).all()


def test_two_tip_analytic_optimum_zero_and_small_bound():
    """Check two tip analytic optimum zero and small bound."""
    t = toytree.tree("(a:.05,b:.15):3;")
    a = {"a": "A" * 100, "b": "A" * 90 + "C" * 10}
    r = fit(t, a, full=True)
    expected = -0.75 * np.log1p(-4 * 0.1 / 3)
    assert sum(n.dist for n in r["tree"][:-1]) == pytest.approx(expected, abs=1e-6)
    assert r["tree"][1].dist / r["tree"][0].dist == pytest.approx(3)
    z = fit(t, {"a": "A" * 100, "b": "A" * 100}, full=True)
    assert z["tree"].nnodes == 3 and z["edges"].zero_bound.sum() == 2
    tiny = toytree.tree("(a:.00001,b:.00001);")
    r = fit(tiny, {"a": "A" * 100, "b": "A" * 100}, max_length=0.0001)
    assert sum(n.dist for n in r[:-1]) == pytest.approx(0, abs=1e-8)


def test_impossible_start_and_upper_bound():
    """Check impossible start and upper bound."""
    t = toytree.tree("(a:0,b:0,c:0);")
    a = {"a": "AACG" * 30, "b": "ACCG" * 30, "c": "ATCG" * 30}
    r = fit(t, a, full=True)
    assert np.isfinite(r["log_likelihood"]) and r["initial_log_likelihood"] == -np.inf
    with pytest.warns(UserWarning, match="upper-bound"):
        r = fit(
            toytree.tree("(a:0,b:0);"),
            {"a": "A" * 40, "b": "ACGT" * 10},
            max_length=0.2,
            full=True,
        )
    assert r["edges"].upper_bound.sum() == 2


@pytest.mark.parametrize(
    "a", [{"a": "NN", "b": "AA"}, {"a": "AN", "b": "NA"}, {"a": "RR", "b": "YY"}]
)
def test_uninformative_fit(a):
    """Check uninformative fit."""
    # The disjoint partial-code case is informative and reaches a bound.
    if a["a"] == "RR":
        with pytest.warns(UserWarning):
            fit(toytree.tree("(a:.1,b:.1);"), a, max_length=1)
    else:
        with pytest.raises(ToytreeError):
            fit(toytree.tree("(a:.1,b:.1);"), a)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_iter": 0},
        {"max_iter": True},
        {"tol": 0},
        {"max_length": np.inf},
        {"full": 1},
        {"model": "JC69"},
    ],
)
def test_fit_validation(kwargs):
    """Check fit validation."""
    with pytest.raises(ToytreeError):
        fit(toytree.tree("(a:.1,b:.1);"), {"a": "AA", "b": "AC"}, **kwargs)


def test_failures_and_input_validation():
    """Check failures and input validation."""
    t = toytree.tree("(a:.1,b:.2,c:.3);")
    a = simulate(t, 300, seed=1)
    with pytest.raises(ToytreeError, match="converge"):
        fit(t, a, max_iter=1)
    with pytest.raises(ToytreeError):
        likelihood(t, {"a": "AC", "b": "AC"})
    with pytest.raises(ToytreeError):
        likelihood(t, a, ambiguity="fractional")
    t[0]._dist = -1
    with pytest.raises(ToytreeError):
        likelihood(t, a)
    with pytest.raises(ToytreeError):
        simulate(t)
    for n in [0, True, 1.2]:
        with pytest.raises(ToytreeError):
            simulate(toytree.tree("a;"), n)


def test_phangorn_references():
    """Check phangorn references."""
    path = Path(__file__).parents[2] / "validation/sequence_tree/references.json"
    if not path.exists():
        pytest.fail("Generate and save independent references")
    data = json.loads(path.read_text())
    tree = toytree.tree(data["newick"])
    for row in data["evaluations"]:
        model = model_for(row["model"])
        assert likelihood(tree, data["alignment"], model=model) == pytest.approx(
            row["log_likelihood"], abs=1e-8
        )
        result = fit(tree, data["alignment"], model=model, full=True)
        assert result["log_likelihood"] == pytest.approx(
            row["fitted_log_likelihood"], abs=2e-5
        )
        # Compare named pairwise paths, independent of internal indexing/order.
        ref = toytree.tree(row["fitted_newick"])
        for a, b in itertools.combinations(tree.get_tip_labels(), 2):
            assert result["tree"].distance.get_node_distance(a, b) == pytest.approx(
                ref.distance.get_node_distance(a, b), abs=3e-4
            )


def test_two_tip_pair_likelihood_equivalence():
    """Check two tip pair likelihood equivalence."""
    from toytree.infer.src.distance.sequence_distance import _alignment
    from toytree.infer.src.distance.sequence_likelihood import _pair_likelihood

    a = {"a": "ACGTRYKM", "b": "AGGTCCRY"}
    codes, _ = _alignment(a, "fractional")
    model = model_for("GTR")
    objective = _pair_likelihood(model, codes[0], codes[1])
    # The pair helper returns mean negative log likelihood.
    assert likelihood(toytree.tree("(a:.2,b:.3);"), a, model=model) == pytest.approx(
        -objective(0.5) * 8, abs=1e-12
    )


def test_all_zero_group_allocation_and_flat_coverage():
    """Check all zero group allocation and flat coverage."""
    t = toytree.tree("(a:0,b:0);")
    result = fit(t, {"a": "A" * 90 + "C" * 10, "b": "A" * 100}, full=True)
    assert result["tree"][0].dist == pytest.approx(result["tree"][1].dist)
    t = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    a = {"a": "AANN", "b": "ACNN", "c": "NNAA", "d": "NNAC"}
    with pytest.warns(UserWarning, match="flat"):
        r = fit(t, a, full=True)
    assert r["edges"].locally_flat.any()
