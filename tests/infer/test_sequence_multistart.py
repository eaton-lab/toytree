"""Independent multi-start results, reproducible generation, and failure reporting."""

import warnings

import numpy as np
import pytest
from numpy.testing import assert_allclose

import toytree
from toytree.infer.src.search import sequence_multistart as multi
from toytree.utils import ToytreeError


@pytest.fixture(scope="module")
def example():
    """Simulate an informative quartet with a deliberately incorrect start."""
    truth = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = truth.pcm.simulate_sequence_alignment(
        500, seed=21, return_type="alignment"
    )
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    return truth, wrong, alignment


def test_matches_independent_runs(example):
    """Every supplied start equals a standalone search and best selection is exact."""
    truth, wrong, alignment = example
    before = [t.write() for t in (truth, wrong)]
    result = multi.search_sequence_tree_multistart([truth, wrong], alignment, full=True)
    independent = [
        toytree.infer.search_sequence_tree(t, alignment, full=True)
        for t in (truth, wrong)
    ]
    for a, b in zip(result["results"], independent):
        assert a["tree"].write() == b["tree"].write()
        assert a["log_likelihood"] == b["log_likelihood"]
    best = max(range(2), key=lambda i: independent[i]["log_likelihood"])
    assert result["best_start"] == best
    assert result["complete"]
    assert result["log_likelihood"] == independent[best]["log_likelihood"]
    assert [t.write() for t in (truth, wrong)] == before
    assert (result["starts"].log_likelihood_gap >= 0).all()
    assert result["tree"] is not (truth, wrong)[best]


def test_seeded_generation_and_row_order(example):
    """Generated starting trees agree with explicitly reproduced random draws."""
    truth, _, alignment = example
    kwargs = dict(n_random=2, seed=87, max_rounds=0, full=True)
    with pytest.warns(RuntimeWarning, match="max_rounds"):
        first = multi.search_sequence_tree_multistart([truth], alignment, **kwargs)
    with pytest.warns(RuntimeWarning, match="max_rounds"):
        second = multi.search_sequence_tree_multistart(
            [truth], alignment.select_taxa(list(reversed(alignment.names))), **kwargs
        )
    assert (
        first["starts"].initial_topology.tolist()
        == second["starts"].initial_topology.tolist()
    )
    assert_allclose(
        first["starts"].log_likelihood, second["starts"].log_likelihood, atol=1e-8
    )
    rng = np.random.default_rng(87)
    for i in (1, 2):
        start = toytree.rtree.random_topology(
            4, names=sorted(alignment.names), seed=rng
        ).unroot()
        for node in start[:-1]:
            node._dist = 0.1
        start._update()
        with pytest.warns(RuntimeWarning, match="max_rounds"):
            manual = toytree.infer.search_sequence_tree(
                start, alignment, max_rounds=0, full=True
            )
        assert first["results"][i]["tree"].write() == manual["tree"].write()
        assert first["starts"].loc[i, "source"] == "random"


def test_duplicates_tie_and_tree_return(example):
    """Exact tied scores retain the first start and duplicate starts remain visible."""
    tree, _, alignment = example
    result = multi.search_sequence_tree_multistart(
        [tree, tree.copy()], alignment, full=True
    )
    assert result["best_start"] == 0
    assert len(result["results"]) == 2
    assert result["results"][0]["tree"] is not result["results"][1]["tree"]
    assert result["starts"].log_likelihood_gap.tolist() == [0.0, 0.0]
    returned = multi.search_sequence_tree_multistart(tree, alignment)
    assert isinstance(returned, toytree.ToyTree)
    assert returned.write() == result["tree"].write()


def test_random_only_and_generator_consumption(example):
    """An empty supplied collection can request reproducible random-only searches."""
    alignment = example[2]
    rng = np.random.default_rng(3)
    original_state = str(rng.bit_generator.state)
    result = multi.search_sequence_tree_multistart(
        [], alignment, n_random=1, seed=rng, full=True
    )
    assert str(rng.bit_generator.state) != original_state
    assert result["starts"].source.tolist() == ["random"]
    assert set(result["tree"].get_tip_labels()) == set(alignment.names)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(n_random=-1),
        dict(n_random=True),
        dict(n_random=1.2),
        dict(seed=True),
        dict(seed=-1),
        dict(seed=2.5),
        dict(seed="12"),
        dict(max_rounds=-1),
        dict(max_evaluations=False),
        dict(max_iter=0),
        dict(tol=np.nan),
        dict(full=1),
    ],
)
def test_controls_before_search(example, monkeypatch, kwargs):
    """Malformed controls fail before running a start."""

    def unexpected(*args, **kw):
        pytest.fail("search ran before validation")

    monkeypatch.setattr(multi, "search_sequence_tree", unexpected)
    with pytest.raises(ToytreeError):
        multi.search_sequence_tree_multistart(example[0], example[2], **kwargs)


@pytest.mark.parametrize(
    "kind",
    [
        "empty",
        "none",
        "bad_tree",
        "labels",
        "lengths",
        "model",
        "ambiguity",
        "unobserved",
    ],
)
def test_preflight_all_starts(example, monkeypatch, kind):
    """Reject invalid starts or shared assumptions before numerical searches."""
    tree, _, alignment = example
    trees = [tree, tree.copy()]
    kwargs = {}
    if kind == "empty":
        trees = []
    elif kind == "none":
        trees = None
    elif kind == "bad_tree":
        trees[1] = "not a tree"
    elif kind == "labels":
        trees[1][0].name = "unknown"
    elif kind == "lengths":
        trees[1][0]._dist = 11
    elif kind == "model":
        kwargs["model"] = "JC69"
    elif kind == "ambiguity":
        kwargs["ambiguity"] = "fractional"
    elif kind == "unobserved":
        alignment = alignment.to_dict()
        alignment["a"] = "N" * 500

    def unexpected(*args, **kw):
        pytest.fail("search ran before all starts were validated")

    monkeypatch.setattr(multi, "search_sequence_tree", unexpected)
    with pytest.raises(ToytreeError):
        multi.search_sequence_tree_multistart(trees, alignment, **kwargs)


def test_failed_initial_fit_and_all_failures(example, monkeypatch):
    """A failed start remains recorded and cannot replace a verified result."""
    tree, wrong, alignment = example
    original = multi.search_sequence_tree
    calls = []

    def sometimes(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            raise ToytreeError("injected failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(multi, "search_sequence_tree", sometimes)
    with pytest.warns(RuntimeWarning, match="failed before"):
        result = multi.search_sequence_tree_multistart(
            [tree, wrong], alignment, full=True
        )
    assert result["best_start"] == 1
    assert result["results"][0] is None
    assert result["starts"].loc[0, "stop_reason"] == "initial_fit_failed"
    assert result["starts"].loc[0, "error"] == "injected failure"
    assert np.isnan(result["starts"].loc[0, "log_likelihood_gap"])
    assert not result["complete"]

    def always(*args, **kwargs):
        raise ToytreeError("all failed")

    monkeypatch.setattr(multi, "search_sequence_tree", always)
    with pytest.raises(ToytreeError, match="All initial sequence fits failed"):
        multi.search_sequence_tree_multistart([tree, wrong], alignment, full=True)


def test_verified_incomplete_winner(example, monkeypatch):
    """A budget-limited verified tree remains eligible without claiming completion."""
    tree, wrong, alignment = example
    with pytest.warns(RuntimeWarning, match="max_rounds"):
        result = multi.search_sequence_tree_multistart(
            [tree, wrong], alignment, max_rounds=0, full=True
        )
    assert result["best_start"] == 0
    assert not result["complete"]
    assert result["starts"].stop_reason.tolist() == ["max_rounds", "max_rounds"]
    assert_allclose(
        result["log_likelihood"],
        toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment),
        atol=1e-8,
    )
    assert not result["starts"].proposals.any()


def test_fixed_gamma_assumptions(example):
    """All starts use identical model, mixture, and observation assumptions."""
    tree, wrong, _ = example
    model = toytree.infer.NucleotideModel("K80", kappa=3)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    alignment = tree.pcm.simulate_sequence_alignment(
        300, model=model, rate_mixture=mixture, seed=41, return_type="alignment"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = multi.search_sequence_tree_multistart(
            [tree, wrong], alignment, model=model, rate_mixture=mixture, full=True
        )
    for fit in result["results"]:
        assert fit is not None
        assert_allclose(fit["model"]._q, model._q)
        assert_allclose(fit["rate_mixture"].rates, mixture.rates)
        exact = toytree.infer.sequence_tree_loglikelihood(
            fit["tree"], alignment, model=model, rate_mixture=mixture
        )
        assert_allclose(fit["log_likelihood"], exact, atol=1e-7)


def test_screening_scope_reference():
    """Distinguish exact cached scores from the limited scope of local fitting."""
    import json
    from pathlib import Path

    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

    base = Path(__file__).parents[2] / "validation/sequence_search"
    studies = [
        json.loads(s) for s in (base / "reliability.jsonl").read_text().splitlines()
    ]
    case = next(
        c
        for c in studies
        if c["taxa"] == 6
        and c["shape"] == "balanced"
        and c["scenario"] == "long_homogeneous"
        and c["seed"] == 29
    )
    records = json.loads((base / "screening_audit.json").read_text())
    audit = next(
        c
        for c in records
        if c["shape"] == "balanced"
        and c["scenario"] == "long_homogeneous"
        and c["seed"] == 29
        and c["offset"] == 100
    )
    neighbor = next(c for c in audit["neighbors"] if c["missed_above_numerical_margin"])
    tree = toytree.tree(audit["tree"])
    cache = EdgeLikelihoodCache(tree, case["alignment"])
    local = next(
        c
        for c in cache.neighborhoods()
        if [c.u, c.v] == neighbor["edge"] and list(c.order) == neighbor["order"]
    )
    lengths, score = local.fit(10, 500, 1e-6)
    candidate = cache.materialize(local, lengths)
    exact = toytree.infer.sequence_tree_loglikelihood(candidate, case["alignment"])
    assert_allclose(score, exact, atol=1e-7)
    assert score < audit["log_likelihood"]
    full = toytree.infer.fit_sequence_tree(candidate, case["alignment"], full=True)
    assert full["log_likelihood"] > audit["log_likelihood"] + 1
    assert_allclose(
        full["log_likelihood"] - audit["log_likelihood"],
        neighbor["full_gain"],
        atol=1e-4,
    )
