"""Independent category marginalization, derivatives, simulation and workflows."""

from dataclasses import FrozenInstanceError
from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

import toytree
from toytree.infer import NucleotideModel, SiteRateMixture
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.distance.sequence_likelihood import _pair_likelihood
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.utils import ToytreeError


@pytest.mark.parametrize(
    "rates,weights",
    [
        ([], None),
        ([0, 0], None),
        ([-1, 2], None),
        ([np.inf, 1], None),
        ([np.nan], None),
        ([[1, 2]], None),
        ([True], None),
        ([1, 2], [1]),
        ([1, 2], [0, 1]),
        ([1, 2], [-1, 2]),
        ([1, 2], [0.2, 0.2]),
        ([1, 2], [np.nan, 0.5]),
        ([1e-300, 1e300], None),
    ],
)
def test_invalid_mixture(rates, weights):
    """Reject undefined or numerically unrepresentable category distributions."""
    with pytest.raises(ToytreeError):
        SiteRateMixture(rates, weights)


def test_immutable_mean_one():
    """Normalize relative rates without retaining mutable input arrays."""
    rates, weights = np.array([1.0, 4.0]), np.array([0.75, 0.25])
    mixture = SiteRateMixture(rates, weights)
    rates[:] = 2
    weights[:] = 0.5
    assert mixture.weights == (0.75, 0.25)
    assert np.dot(mixture.rates, mixture.weights) == pytest.approx(1)
    with pytest.raises(FrozenInstanceError):
        mixture.rates = (1.0,)
    assert SiteRateMixture([1e308, 1e308]).rates == (1.0, 1.0)


def enumerated(tree, observed, model, mixture):
    """Sum categories and every ancestral-state assignment using SciPy expm."""
    indicators = {
        "A": {0},
        "C": {1},
        "G": {2},
        "T": {3},
        "R": {0, 2},
        "N": set(range(4)),
    }
    total = 0.0
    for rate, weight in zip(mixture.rates, mixture.weights):
        matrices = {n.idx: expm(model.q_matrix * n.dist * rate) for n in tree[:-1]}
        for states in product(range(4), repeat=tree.nnodes):
            if any(
                states[n.idx] not in indicators[observed[n.name]]
                for n in tree[: tree.ntips]
            ):
                continue
            probability = model.base_frequencies[states[-1]]
            for n in tree[:-1]:
                probability *= matrices[n.idx][states[n.up.idx], states[n.idx]]
            total += weight * probability
    return np.log(total)


@pytest.mark.parametrize("name", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("rates", [[0.1, 3], [0, 3], [1, 1]])
def test_enumerated_site_likelihood(name, rates):
    """Mix whole-tree likelihoods, including incompatible invariant sites."""
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3);")
    kwargs = (
        {} if name in ("JC69", "K80") else dict(base_frequencies=[0.35, 0.15, 0.2, 0.3])
    )
    if name == "GTR":
        kwargs["exchangeabilities"] = [1, 2, 3, 4, 5, 6]
    model = NucleotideModel(name, **kwargs)
    mixture = SiteRateMixture(rates, [0.4, 0.6])
    alignment = dict(a="AANR", b="ACNA", c="AGNG")
    actual = toytree.infer.sequence_tree_loglikelihood(
        tree, alignment, model=model, rate_mixture=mixture, full=True
    )
    expected = [
        enumerated(tree, {k: v[i] for k, v in alignment.items()}, model, mixture)
        for i in range(4)
    ]
    np.testing.assert_allclose(actual["site_log_likelihoods"], expected, atol=2e-13)
    assert actual["site_log_likelihoods"].iloc[2] == 0


@pytest.mark.parametrize("rates", [[0.1, 2], [0, 2]])
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
def test_mixture_scores(rates, ambiguity):
    """Independently differentiate edge lengths and all selected model parameters."""
    tree = toytree.tree("(((a:0):.1,b:.2):.15,c:.3,d:.2);")
    alignment = dict(a="ARNACA", b="ACNACA", c="AGNACA", d="ATNATA")
    model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    mixture = SiteRateMixture(rates, [0.4, 0.6])
    ctx = _SequencePruning(tree, alignment, model, ambiguity, mixture)
    coordinates = ModelCoordinates(
        model, ("kappa", "base_frequencies"), (1e-3, 1e3), 1e-6
    )
    values = coordinates.starts
    lengths = np.array([n.dist for n in tree])
    _, gradient = ctx.evaluate(lengths, True, coordinates.derivatives(values))
    model_score = ctx.model_scores.copy()
    for i in range(tree.nnodes - 1):
        lo, hi = lengths.copy(), lengths.copy()
        lo[i] = max(0, lengths[i] - 1e-6)
        hi[i] += 1e-6
        diff = (
            ctx.counts @ (ctx.evaluate(hi)[0] - ctx.evaluate(lo)[0]) / (hi[i] - lo[i])
        )
        assert gradient[i] == pytest.approx(diff, abs=3e-5, rel=2e-5)
    for i in range(len(values)):
        lo, hi = values.copy(), values.copy()
        lo[i] -= 1e-5
        hi[i] += 1e-5
        ctx.model = coordinates.decode(lo)
        low = ctx.counts @ ctx.evaluate(lengths)[0]
        ctx.model = coordinates.decode(hi)
        high = ctx.counts @ ctx.evaluate(lengths)[0]
        assert model_score[i] == pytest.approx((high - low) / 2e-5, abs=2e-7)


def test_pair_matches_tree():
    """Pair probabilities agree with a two-tip tree including partial states."""
    mixture = SiteRateMixture([0, 0.5, 2], [0.2, 0.4, 0.4])
    model = NucleotideModel("HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    tree = toytree.tree("(a:.1,b:.2);")
    observed = dict(a="AACR", b="ACGA")
    objective = _pair_likelihood(
        model, np.array([0, 0, 1, 4]), np.array([0, 1, 2, 0]), mixture
    )
    likelihood = toytree.infer.sequence_tree_loglikelihood(
        tree, observed, model=model, rate_mixture=mixture
    )
    assert -objective(0.3) * 4 == pytest.approx(likelihood, abs=1e-12)


def test_default_and_simulation():
    """Homogeneous seeded draws remain exact; site categories persist over edges."""
    tree = toytree.tree("((a:.1,b:.2):.1,c:.3);")
    single = SiteRateMixture([7])
    default = tree.pcm.simulate_sequence_alignment(nsites=200, seed=12)
    assert default.to_dict() == tree.pcm.simulate_sequence_alignment(
        nsites=200, seed=12, rate_mixture=single, return_type="dict"
    )
    mixture = SiteRateMixture([0, 2], [0.4, 0.6])
    full = tree.pcm.simulate_sequence_alignment(
        nsites=10000, seed=12, rate_mixture=mixture, full=True
    )
    data = np.array([list(s) for s in full["alignment"].to_dict().values()])
    invariant = full["site_categories"] == 0
    assert invariant.mean() == pytest.approx(0.4, abs=0.02)
    assert np.all(data[:, invariant] == data[0, invariant])
    np.testing.assert_array_equal(
        full["site_rates"], np.array(mixture.rates)[full["site_categories"]]
    )
    assert toytree.infer.sequence_tree_loglikelihood(
        tree, default
    ) == toytree.infer.sequence_tree_loglikelihood(tree, default, rate_mixture=single)


def test_fit_and_bootstrap_workflow():
    """Fit/rescore and prepared bootstrap paths share the same fixed mixture."""
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
    mixture = SiteRateMixture([0.2, 2], [0.6, 0.4])
    model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    data = tree.pcm.simulate_sequence_alignment(
        nsites=800, model=model, rate_mixture=mixture, seed=42, return_type="alignment"
    )
    original = tree.write()
    fit = toytree.infer.fit_sequence_tree(
        tree,
        data,
        model=model,
        rate_mixture=mixture,
        fit_parameters=("kappa", "base_frequencies"),
        full=True,
    )
    score = toytree.infer.sequence_tree_loglikelihood(
        fit["tree"], data, model=fit["fitted_model"], rate_mixture=fit["rate_mixture"]
    )
    assert score == pytest.approx(fit["log_likelihood"], abs=1e-10)
    assert tree.write() == original
    workflow = toytree.infer.infer_distance_tree(
        data,
        distance_method="likelihood",
        branch_lengths="likelihood",
        model=model,
        rate_mixture=mixture,
        fixed_parameters="all",
        nreplicates=2,
        seed=3,
        full=True,
    )
    assert workflow["fitting"]["likelihood"]["rate_mixture"] == mixture
    rng = np.random.default_rng(3)
    for actual in workflow["bootstrap"]["trees"]:
        sampled = data.select_sites(rng.integers(0, data.nsites, size=data.nsites))
        expected = toytree.infer.infer_distance_tree(
            sampled, distance_method="likelihood", branch_lengths="joining",
            model=model, rate_mixture=mixture, fixed_parameters="all",
        )
        assert actual.write() == expected.write()


@pytest.mark.parametrize("rates", [[0.01, 0.2, 4], [0, 2]])
def test_root_and_category_order_invariance(rates):
    """Marginalization is independent of category order and drawing root."""
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
    observed = dict(a="ACGRN", b="ATGR?", c="CCGA-", d="TCAN.")
    mixture = SiteRateMixture(rates)
    score = toytree.infer.sequence_tree_loglikelihood(
        tree, observed, rate_mixture=mixture
    )
    reverse = SiteRateMixture(mixture.rates[::-1], mixture.weights[::-1])
    assert score == pytest.approx(
        toytree.infer.sequence_tree_loglikelihood(
            tree.root("a"), observed, rate_mixture=reverse
        ),
        abs=1e-12,
    )


def test_impossible_and_unknown_sites():
    """An invariant category must not conceal an impossible entire mixture."""
    tree = toytree.tree("(a:0,b:0);")
    mixture = SiteRateMixture([0, 2])
    assert (
        toytree.infer.sequence_tree_loglikelihood(
            tree, dict(a="A", b="C"), rate_mixture=mixture
        )
        == -np.inf
    )
    assert (
        toytree.infer.sequence_tree_loglikelihood(
            tree, dict(a="N", b="?"), rate_mixture=mixture
        )
        == 0
    )
    with pytest.raises(ToytreeError):
        toytree.infer.fit_sequence_tree(tree, dict(a="N", b="?"), rate_mixture=mixture)


def test_pair_distance_against_expected_jc69_frequencies():
    """Large deterministic counts recover the generating mixed pair distance."""
    mixture = SiteRateMixture([0.1, 3], [0.6, 0.4])
    distance = 0.5
    same = 0.25 + 0.75 * sum(
        w * np.exp(-4 * r * distance / 3)
        for r, w in zip(mixture.rates, mixture.weights)
    )
    n = 100000
    matches = round(same * n)
    observed = dict(a="A" * n, b="A" * matches + "C" * (n - matches))
    fitted = toytree.infer.sequence_distance_matrix_ml(observed, rate_mixture=mixture)
    assert fitted.iloc[0, 1] == pytest.approx(distance, abs=2e-5)


def test_seeded_homogeneous_simulation_reference():
    """Retain the original homogeneous random draws and traversal order."""
    tree = toytree.tree("((a:.1,b:0):.2,c:.3);")
    model = NucleotideModel("HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    rng = np.random.default_rng(14)
    states = {tree.treenode.idx: rng.choice(4, size=100, p=model.base_frequencies)}
    for parent in tree.treenode.traverse("preorder"):
        for child in parent.children:
            if child.dist == 0:
                states[child.idx] = states[parent.idx].copy()
            else:
                cdf = model.transition_matrix(child.dist).cumsum(axis=1)
                cdf[:, -1] = 1
                states[child.idx] = (
                    rng.random(100)[:, None] > cdf[states[parent.idx]]
                ).sum(axis=1)
    expected = {
        n.name: "".join("ACGT"[i] for i in states[n.idx]) for n in tree[: tree.ntips]
    }
    assert (
        tree.pcm.simulate_sequence_alignment(
            nsites=100, model=model, seed=14, return_type="dict"
        )
        == expected
    )


def test_category_conditioned_simulation():
    """Within categories, pair frequencies match independent JC69 predictions."""
    tree = toytree.tree("(a:.1,b:.2);")
    mixture = SiteRateMixture([0.1, 3], [0.7, 0.3])
    sim = tree.pcm.simulate_sequence_alignment(
        nsites=50000, rate_mixture=mixture, seed=21, full=True
    )
    a, b = [np.array(list(v)) for v in sim["alignment"].to_dict().values()]
    for category, rate in enumerate(mixture.rates):
        selected = sim["site_categories"] == category
        expected = 0.25 + 0.75 * np.exp(-4 * 0.3 * rate / 3)
        assert (a[selected] == b[selected]).mean() == pytest.approx(expected, abs=0.015)


def test_single_tip_and_scaled_overflow():
    """Singletons retain root probabilities; unrepresentable scaled edges raise."""
    tree = toytree.tree("a;")
    model = NucleotideModel("F81", base_frequencies=[0.35, 0.15, 0.2, 0.3])
    mixture = SiteRateMixture([0, 3])
    score = toytree.infer.sequence_tree_loglikelihood(
        tree, dict(a="ACGN"), model=model, rate_mixture=mixture
    )
    assert score == pytest.approx(np.log(0.35 * 0.15 * 0.2), abs=1e-12)
    tree = toytree.tree("(a:10,b:10);")
    extreme = SiteRateMixture([0, 1], [1, 1e-308])
    with pytest.raises(ToytreeError, match="precision"):
        toytree.infer.sequence_tree_loglikelihood(
            tree, dict(a="A", b="C"), rate_mixture=extreme
        )
