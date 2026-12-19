"""Full-neighbor checks, total budgets, and reproducible perturb-and-refine runs."""

import warnings

import numpy as np
import pytest
from numpy.testing import assert_allclose

import toytree
from toytree.infer.src.search import sequence_perturb as perturb
from toytree.infer.src.search import sequence_search as search
from toytree.utils import ToytreeError


@pytest.fixture(scope="module")
def example():
    """Simulate a quartet and retain a deliberately wrong start."""
    truth = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = truth.pcm.simulate_sequence_alignment(
        500, seed=21, return_type="alignment"
    )
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    return truth, wrong, alignment


def quiet(func, *args, **kwargs):
    """Quiet."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return func(*args, **kwargs)


def test_audited_endpoint_independent_neighbors(example):
    """Test audited endpoint independent neighbors."""
    truth, wrong, alignment = example
    result = search.search_sequence_tree(
        wrong, alignment, verify_neighbors=True, full=True
    )
    assert result["neighborhood_verified"]
    assert result["stop_reason"] == "no_improving_refitted_nni"
    assert result["tree"].get_topology_id() == truth.get_topology_id()
    last = result["history"].tail(2)
    assert last.refitted_log_likelihood.notna().all()
    for neighbor in toytree.mod.iter_nni_n(result["tree"], order="sorted"):
        fitted = toytree.infer.fit_sequence_tree(neighbor, alignment, full=True)
        assert fitted["log_likelihood"] <= result["log_likelihood"] + 1e-6
    assert (
        result["full_refits"]
        == 1 + result["history"].refitted_log_likelihood.notna().sum()
    )


@pytest.mark.parametrize("limit", [1, 2, 3])
def test_exact_audit_budget(example, limit):
    """Test exact audit budget."""
    tree, _, alignment = example
    result = quiet(
        search.search_sequence_tree,
        tree,
        alignment,
        verify_neighbors=True,
        max_refits=limit,
        full=True,
    )
    assert result["full_refits"] == limit
    assert result["search_complete"] == (limit == 3)
    assert result["neighborhood_verified"] == (limit == 3)
    assert result["stop_reason"] == (
        "no_improving_refitted_nni" if limit == 3 else "max_refits"
    )


def test_audit_failure_keeps_verified_tree(example, monkeypatch):
    """Test audit failure keeps verified tree."""
    tree, _, alignment = example
    original = search.fit_sequence_tree
    calls = []

    def fail(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise ToytreeError("audit failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(search, "fit_sequence_tree", fail)
    result = quiet(
        search.search_sequence_tree, tree, alignment, verify_neighbors=True, full=True
    )
    assert not result["neighborhood_verified"]
    assert result["full_refits"] == 2
    assert result["stop_reason"] == "numerical_failure"
    assert result["errors"] == ["audit failure"]
    assert_allclose(
        result["log_likelihood"],
        toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment),
    )


def test_seeded_walks_and_best_retention(example):
    """Test seeded walks and best retention."""
    tree, _, alignment = example
    before = tree.write()
    opts = dict(n_perturbations=2, perturbation_steps=2, seed=4, full=True)
    result = quiet(perturb.search_sequence_tree_perturb, tree, alignment, **opts)
    repeated = quiet(perturb.search_sequence_tree_perturb, tree, alignment, **opts)
    assert result["attempts"].equals(repeated["attempts"])
    rng = np.random.default_rng(4)
    best = result["results"][0]
    for index in (1, 2):
        candidate = best["tree"].copy()
        walk = []
        for _ in range(2):
            neighbors = list(toytree.mod.iter_nni_n(candidate, order="sorted"))
            candidate = neighbors[int(rng.integers(len(neighbors)))]
            walk.append(candidate.get_topology_id())
        assert tuple(walk) == result["attempts"].loc[index, "walk"]
        independent = search.search_sequence_tree(
            candidate, alignment, verify_neighbors=True, max_rounds=20, full=True
        )
        assert_allclose(
            independent["log_likelihood"],
            result["results"][index]["log_likelihood"],
            atol=1e-8,
        )
        if result["attempts"].loc[index, "accepted"]:
            best = result["results"][index]
    assert (np.diff(result["attempts"].best_log_likelihood) >= 0).all()
    assert result["perturbation_moves"] == 4
    assert tree.write() == before
    assert result["tree"] is not tree
    assert result["proposals"] == sum(r["proposals"] for r in result["results"])
    assert result["full_refits"] == sum(r["full_refits"] for r in result["results"])


@pytest.mark.parametrize(
    "proposals,refits", [(0, 10), (1, 10), (100, 1), (100, 4), (5, 100)]
)
def test_total_work_limits(example, proposals, refits):
    """Test total work limits."""
    tree, _, alignment = example
    result = quiet(
        perturb.search_sequence_tree_perturb,
        tree,
        alignment,
        n_perturbations=3,
        max_evaluations=proposals,
        max_refits=refits,
        full=True,
    )
    assert result["proposals"] <= proposals
    assert result["full_refits"] <= refits
    assert result["perturbation_moves"] <= 9
    assert not result["complete"]
    assert_allclose(
        result["log_likelihood"],
        toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment),
    )


def test_failed_perturbed_fit_counted(example, monkeypatch):
    """Test failed perturbed fit counted."""
    tree, _, alignment = example
    original = perturb.search_sequence_tree
    calls = []

    def fail(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise ToytreeError("bad perturbed fit")
        return original(*args, **kwargs)

    monkeypatch.setattr(perturb, "search_sequence_tree", fail)
    result = quiet(
        perturb.search_sequence_tree_perturb,
        tree,
        alignment,
        n_perturbations=2,
        seed=4,
        full=True,
    )
    assert result["results"][1] is None
    assert result["attempts"].loc[1, "error"] == "bad perturbed fit"
    assert result["attempts"].loc[1, "full_refits"] == 1
    assert result["full_refits"] == 1 + sum(
        r["full_refits"] for r in result["results"] if r is not None
    )
    assert len(result["results"]) == 3


@pytest.mark.parametrize(
    "kw",
    [
        dict(max_refits=0),
        dict(max_refits=True),
        dict(verify_neighbors=1),
        dict(n_perturbations=-1),
        dict(perturbation_steps=0),
        dict(seed=True),
        dict(seed=-1),
    ],
)
def test_invalid_controls(example, monkeypatch, kw):
    """Test invalid controls."""

    def unexpected(*args, **kwargs):
        pytest.fail("fit ran before validation")

    monkeypatch.setattr(perturb, "search_sequence_tree", unexpected)
    with pytest.raises(ToytreeError):
        perturb.search_sequence_tree_perturb(example[0], example[2], **kw)


def test_default_single_start_unchanged(example):
    """Test default single start unchanged."""
    tree, _, alignment = example
    a = search.search_sequence_tree(tree, alignment, full=True)
    b = search.search_sequence_tree(
        tree, alignment, verify_neighbors=False, max_refits=None, full=True
    )
    assert a["tree"].write() == b["tree"].write()
    assert a["history"].equals(b["history"])
    assert a["stop_reason"] == "no_improving_nni"
    assert not a["neighborhood_verified"]


def test_partial_audit_improvement_retained(example):
    """Test partial audit improvement retained."""
    _, tree, alignment = example
    # Every neighbor of a quartet optimizes all five edges. Allow only the
    # initial fit and one candidate, demonstrating bounded verified progress.
    result = quiet(
        search.search_sequence_tree,
        tree,
        alignment,
        max_refits=2,
        verify_neighbors=True,
        full=True,
    )
    assert result["log_likelihood"] > result["initial_log_likelihood"]
    assert not result["search_complete"]
    assert result["full_refits"] == 2


def test_screened_out_improvement_and_partial_audit(example, monkeypatch):
    """A truthful but restricted local screen cannot hide a full-fit improvement."""
    from toytree.infer.src.search._sequence_nni import LocalNNI

    def unchanged_lengths(local, *args):
        return local.start.copy(), local.evaluate(local.start)[0]

    monkeypatch.setattr(LocalNNI, "fit", unchanged_lengths)
    truth, wrong, alignment = example
    screened = search.search_sequence_tree(wrong, alignment, full=True)
    assert screened["accepted_moves"] == 0
    assert screened["search_complete"]
    audited = search.search_sequence_tree(
        wrong, alignment, verify_neighbors=True, full=True
    )
    assert audited["log_likelihood"] > screened["log_likelihood"] + 1
    assert "audit_accepted" in set(audited["history"].status)
    assert audited["tree"].get_topology_id() == truth.get_topology_id()
    partial = quiet(
        search.search_sequence_tree,
        wrong,
        alignment,
        verify_neighbors=True,
        max_refits=3,
        full=True,
    )
    assert partial["log_likelihood"] > screened["log_likelihood"] + 1
    assert not partial["neighborhood_verified"]
    assert partial["full_refits"] == 3


def test_tree_only_and_no_perturbations(example):
    """Zero perturbations reproduces the single audited search."""
    tree, _, alignment = example
    result = perturb.search_sequence_tree_perturb(
        tree, alignment, n_perturbations=0, full=True
    )
    direct = search.search_sequence_tree(
        tree, alignment, verify_neighbors=True, full=True
    )
    assert result["tree"].write() == direct["tree"].write()
    plain = perturb.search_sequence_tree_perturb(tree, alignment, n_perturbations=0)
    assert isinstance(plain, toytree.ToyTree)
    assert plain.write() == direct["tree"].write()
    assert result["complete"]


def test_fixed_mixture_and_tip_feature_ownership(example):
    """Keep fixed likelihood assumptions and independently owned tip metadata."""
    tree, _, _ = example
    tree = tree.copy()
    for tip in tree[: tree.ntips]:
        tip.tags = [tip.name]
    model = toytree.infer.NucleotideModel("K80", kappa=3)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    alignment = tree.pcm.simulate_sequence_alignment(
        250, model=model, rate_mixture=mixture, seed=41, return_type="alignment"
    )
    before = alignment.to_numpy()
    result = quiet(
        perturb.search_sequence_tree_perturb,
        tree,
        alignment,
        model=model,
        rate_mixture=mixture,
        n_perturbations=1,
        seed=12,
        full=True,
    )
    for run in result["results"]:
        assert run is not None
        assert_allclose(run["model"]._q, model._q)
        assert_allclose(run["rate_mixture"].rates, mixture.rates)
        assert_allclose(
            run["log_likelihood"],
            toytree.infer.sequence_tree_loglikelihood(
                run["tree"], alignment, model=model, rate_mixture=mixture
            ),
            atol=1e-7,
        )
        for tip in run["tree"][: tree.ntips]:
            original = tree.get_nodes(tip.name)[0]
            assert tip.tags == original.tags
            assert tip.tags is not original.tags
    np.testing.assert_array_equal(alignment.to_numpy(), before)


def test_cache_failure_retains_work_counts(example, monkeypatch):
    """A failed later cache build returns its previous verified fit and counts."""
    tree, _, alignment = example
    original = search.EdgeLikelihoodCache
    calls = []

    def fail(*args, **kwargs):
        calls.append(1)
        # The first real cache now follows the verified initial fit.
        if len(calls) == 1:
            raise ToytreeError("cache failed")
        return original(*args, **kwargs)

    monkeypatch.setattr(search, "EdgeLikelihoodCache", fail)
    result = quiet(search.search_sequence_tree, tree, alignment, full=True)
    assert result["full_refits"] == 1
    assert result["proposals"] == 0
    assert result["stop_reason"] == "numerical_failure"
    assert result["errors"] == ["cache failed"]
