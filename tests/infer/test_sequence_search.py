"""Directional messages, independent derivatives, and bounded topology search."""

import warnings

import numpy as np
import pytest
from numpy.testing import assert_allclose

import toytree
from toytree.infer.src.search import sequence_search as search
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
from toytree.utils import ToytreeError


@pytest.fixture(scope="module")
def example():
    """Simulate a reproducible informative quartet."""
    truth = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = truth.pcm.simulate_sequence_alignment(
        1500, seed=21, return_type="alignment"
    )
    start = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    return truth, start, alignment


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "mixture",
    [
        None,
        toytree.infer.SiteRateMixture.discrete_gamma(0.7),
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
    ],
)
@pytest.mark.parametrize("ambiguity", ["likelihood", "missing"])
def test_cache_local_and_derivatives(family, mixture, ambiguity):
    """Compare every edge, proposal, and derivative with complete pruning."""
    tree = toytree.tree("((a:.12,b:.2):.05,(c:.15,d:.1):.3,e:.2);")
    options = (
        {}
        if family in ("JC69", "K80")
        else {"base_frequencies": [0.3, 0.2, 0.15, 0.35]}
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    alignment = toytree.Alignment.from_string(
        ">a\nACGTNRYAA\n>b\nATGTNAYAA\n>c\nGCGTNRCAA\n>d\nGCTTNGCAA\n>e\nGCTANRCAA\n"
    )
    cache = EdgeLikelihoodCache(tree, alignment, model, ambiguity, mixture)
    kwargs = dict(model=model, ambiguity=ambiguity, rate_mixture=mixture)
    expected = toytree.infer.sequence_tree_loglikelihood(tree, alignment, **kwargs)
    for u, neighbors in cache.graph.items():
        for v in neighbors:
            assert_allclose(
                cache.counts @ cache.edge_loglikelihood(u, v), expected, atol=1e-11
            )
    neighbors = list(cache.neighborhoods())
    assert len(neighbors) == 2 * (tree.ntips - 3)
    for local in neighbors:
        lengths = local.start * 1.3
        score, gradient = local.evaluate(lengths)
        materialized = cache.materialize(local, lengths)
        assert_allclose(
            score,
            toytree.infer.sequence_tree_loglikelihood(
                materialized, alignment, **kwargs
            ),
            atol=1e-11,
        )
        independent = []
        for i in range(5):
            plus, minus = lengths.copy(), lengths.copy()
            plus[i] += 1e-6
            minus[i] -= 1e-6
            # Full pruning, independently materializing each perturbed tree.
            a = toytree.infer.sequence_tree_loglikelihood(
                cache.materialize(local, plus), alignment, **kwargs
            )
            b = toytree.infer.sequence_tree_loglikelihood(
                cache.materialize(local, minus), alignment, **kwargs
            )
            independent.append((a - b) / 2e-6)
        assert_allclose(gradient, independent, atol=2e-7, rtol=1e-6)
    actual = {cache.materialize(x, x.start).get_topology_id() for x in neighbors}
    expected = {
        x.get_topology_id() for x in toytree.mod.iter_nni_n(tree, n=1, order="sorted")
    }
    assert actual == expected


def test_search_quartet_exhaustive(example):
    """Compare the search with all three independently refitted topologies."""
    truth, start, alignment = example
    result = search.search_sequence_tree(start, alignment, full=True)
    assert result["stop_reason"] == "no_improving_nni"
    assert result["accepted_moves"] == 1
    assert result["tree"].get_topology_id() == truth.get_topology_id()
    scores = []
    for topology in [start, *toytree.mod.iter_nni_n(start, n=1, order="sorted")]:
        fit = toytree.infer.fit_sequence_tree(topology, alignment, full=True)
        scores.append(fit["log_likelihood"])
    assert_allclose(result["log_likelihood"], max(scores), atol=1e-6)
    history = result["history"]
    accepted = history[history.accepted].refitted_log_likelihood.to_numpy()
    assert (np.diff(np.r_[result["initial_log_likelihood"], accepted]) > 0).all()
    repeated = search.search_sequence_tree(start, alignment, full=True)
    assert result["tree"].write() == repeated["tree"].write()
    assert_allclose(
        result["best_fit"]["site_log_likelihoods"].sum(), result["log_likelihood"]
    )


@pytest.mark.parametrize(
    "kwargs,reason",
    [
        ({"max_rounds": 0}, "max_rounds"),
        ({"max_evaluations": 0}, "max_evaluations"),
        ({"max_evaluations": 1}, "max_evaluations"),
        ({"max_rounds": 1}, "max_rounds"),
    ],
)
def test_budgets(example, kwargs, reason):
    """A limited run must return a verified tree with an explicit stop reason."""
    _, tree, alignment = example
    with pytest.warns(RuntimeWarning, match=reason):
        result = search.search_sequence_tree(tree, alignment, full=True, **kwargs)
    assert not result["search_complete"]
    assert result["stop_reason"] == reason
    assert result["proposals"] <= kwargs.get("max_evaluations", 1000)
    assert result["rounds"] <= kwargs.get("max_rounds", 10)
    assert result["log_likelihood"] >= result["initial_log_likelihood"]
    assert_allclose(
        result["log_likelihood"],
        toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment),
        atol=1e-7,
    )


@pytest.mark.parametrize("stage", ["local", "verify", "refit"])
def test_failure_retains_verified_result(example, monkeypatch, stage):
    """Inject each failure stage and retain the preceding verified fit."""
    _, tree, alignment = example
    if stage == "local":

        def failed(*args, **kwargs):
            raise ToytreeError("injected local failure")

        monkeypatch.setattr(LocalNNI, "fit", failed)
    elif stage == "verify":
        original = LocalNNI.fit

        def wrong(self, *args):
            lengths, score = original(self, *args)
            return lengths, score + 100

        monkeypatch.setattr(LocalNNI, "fit", wrong)
    else:
        original = search.fit_sequence_tree
        calls = []

        def failed(*args, **kwargs):
            calls.append(1)
            if len(calls) > 1:
                raise ToytreeError("injected full refit failure")
            return original(*args, **kwargs)

        monkeypatch.setattr(search, "fit_sequence_tree", failed)
    with pytest.warns(RuntimeWarning, match="numerical_failure"):
        result = search.search_sequence_tree(tree, alignment, full=True)
    assert result["stop_reason"] == "numerical_failure"
    assert result["errors"]
    assert result["accepted_moves"] == 0
    assert result["log_likelihood"] == result["initial_log_likelihood"]


def test_ownership_root_and_padding(example):
    """Preserve inputs and tip features while discarding obsolete internal data."""
    _, tree, alignment = example
    tree = tree.root("a")
    tree.treenode._dist = 4
    tree[0].payload = [1, 2]
    for node in tree[tree.ntips :]:
        node.name = "old"
        node.support = 0.9
    before = tree.write()
    result = search.search_sequence_tree(tree, alignment, full=True)
    assert tree.write() == before
    assert not result["tree"].is_rooted()
    assert result["tree"].treenode.dist == 0
    assert all(not n.name and np.isnan(n.support) for n in result["tree"][tree.ntips :])
    copied_tip = result["tree"].get_nodes(tree[0].name)[0]
    copied_tip.payload.append(3)
    assert tree[0].payload == [1, 2]
    padded = {k: v + "N" * 20 for k, v in alignment.to_dict().items()}
    again = search.search_sequence_tree(tree, padded, full=True)
    assert_allclose(again["log_likelihood"], result["log_likelihood"], atol=1e-8)
    assert len(again["best_fit"]["site_log_likelihoods"]) == alignment.nsites + 20
    assert (again["best_fit"]["site_log_likelihoods"].iloc[-20:] == 0).all()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_rounds": True},
        {"max_rounds": -1},
        {"max_evaluations": 1.2},
        {"max_iter": 0},
        {"tol": float("nan")},
        {"max_length": -1},
        {"improvement_tol": 0},
        {"full": 1},
        {"ambiguity": "fractional"},
    ],
)
def test_validation(example, kwargs):
    """Reject invalid controls before numerical work."""
    with pytest.raises(ToytreeError):
        search.search_sequence_tree(example[1], example[2], **kwargs)


@pytest.mark.parametrize(
    "newick",
    ["(a:.1,b:.1,c:.1,d:.1);", "((a:.1):.1,b:.1,c:.1,d:.1);", "(a:.1,b:.1,c:.1);"],
)
def test_nonbinary_and_small(example, newick):
    """Reject unsupported topology shapes explicitly."""
    with pytest.raises(ToytreeError):
        search.search_sequence_tree(toytree.tree(newick), example[2])


def test_gamma_fixed_search(example):
    """Hold the supplied model and rate mixture fixed during search."""
    truth, start, _ = example
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.8)
    alignment = truth.pcm.simulate_sequence_alignment(
        500, seed=22, model=model, rate_mixture=mixture, return_type="alignment"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = search.search_sequence_tree(
            start, alignment, model=model, rate_mixture=mixture, full=True
        )
    assert result["stop_reason"] == "no_improving_nni"
    assert_allclose(result["model"]._q, model._q)
    assert_allclose(result["rate_mixture"].rates, mixture.rates)
    assert result["model"] is not model


def test_independent_phangorn_topologies():
    """Fit all 15 five-tip topologies against a saved independent R reference."""
    import json
    from pathlib import Path

    data = json.loads(
        (
            Path(__file__).parents[2] / "validation/sequence_search/reference.json"
        ).read_text()
    )
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    scores = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for newick, reference in zip(data["inputs"], data["fits"]):
            fit = toytree.infer.fit_sequence_tree(
                toytree.tree(newick), data["alignment"], model=model, full=True
            )
            scores.append(fit["log_likelihood"])
            assert_allclose(scores[-1], reference["log_likelihood"], atol=1e-4, rtol=0)
        result = search.search_sequence_tree(
            toytree.tree(data["inputs"][-1]), data["alignment"], model=model, full=True
        )
    assert result["search_complete"]
    assert_allclose(result["log_likelihood"], max(scores), atol=1e-5, rtol=0)


@pytest.mark.parametrize("length", [0.0, 1e-8, 30.0])
def test_boundary_and_unbalanced_cache(length):
    """Keep scaled messages finite on a long ladder with boundary edges."""
    tree = toytree.rtree.imbtree(60, treeheight=5).unroot()
    for n in tree[:-1]:
        n._dist = length
    tree._update()
    # A compatible repeated pattern has nonzero probability even at all-zero edges.
    alignment = toytree.Alignment({n: "ACGTNN" * 3 for n in tree.get_tip_labels()})
    cache = EdgeLikelihoodCache(tree, alignment)
    full = toytree.infer.sequence_tree_loglikelihood(tree, alignment)
    for local in list(cache.neighborhoods())[::17]:
        score, gradient = local.evaluate(local.start)
        assert_allclose(score, full, atol=1e-10)
        assert np.isfinite(gradient).all()


def test_initial_failure_raises(example, monkeypatch):
    """There is no verified fallback before the first fit succeeds."""

    def fail(*args, **kwargs):
        raise ToytreeError("initial fit failed")

    monkeypatch.setattr(search, "fit_sequence_tree", fail)
    with pytest.raises(ToytreeError, match="initial fit failed"):
        search.search_sequence_tree(example[1], example[2])


def test_complete_scan_at_budget(example):
    """Exactly enough budget for a complete nonimproving scan means completion."""
    result = search.search_sequence_tree(
        example[0], example[2], max_evaluations=2, full=True
    )
    assert result["search_complete"]
    assert result["proposals"] == 2
