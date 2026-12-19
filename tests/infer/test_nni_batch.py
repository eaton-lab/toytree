"""Compatible topology transactions, whole-tree validation, and search budgets."""

import warnings
from dataclasses import replace

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_nni_batch import batching_enabled, compatible_proposals
from toytree.utils import ToytreeError


@pytest.fixture(autouse=True)
def isolated_strategy(monkeypatch):
    """Keep NumPy transaction tests independent of the caller's screen setting."""
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")


def problem():
    """Return enough separated cherries for a nonempty compatible batch."""
    tree = toytree.rtree.unittree(30, seed=11).unroot()
    for node in tree:
        node._dist *= 0.2
    tree._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    alignment = tree.pcm.simulate_sequence_alignment(
        1000, model=model, seed=11, return_type="alignment"
    )
    return tree, alignment, model


def batch_problem():
    """Select disjoint edits without optimizing or depending on likelihoods."""
    tree, alignment, model = problem()
    cache = EdgeLikelihoodCache(tree, alignment, model, backend="numpy")
    proposals = [
        (0.0, local, local.start.copy(), {}) for local in cache.neighborhoods()
    ]
    selected = compatible_proposals(proposals)
    assert len(selected) > 1
    return cache, selected


def test_policy_and_selection(monkeypatch):
    """Keep default off and greedy tie order deterministic."""
    monkeypatch.delenv("TOYTREE_NNI_BATCHING", raising=False)
    assert not batching_enabled()
    monkeypatch.setenv("TOYTREE_NNI_BATCHING", "compatible")
    assert batching_enabled()
    monkeypatch.setenv("TOYTREE_NNI_BATCHING", "typo")
    with pytest.raises(ToytreeError, match="must be"):
        batching_enabled()
    cache, selected = batch_problem()
    touched = set()
    for _, local, _, _ in selected:
        nodes = {local.u, local.v, *local.clades}
        assert not nodes & touched
        touched |= nodes
    assert selected[0][1].proposal == next(cache.state.proposals())


def test_batch_equals_sequential_and_restores():
    """Compare topology and path lengths to separate committed transactions."""
    cache, selected = batch_problem()
    state = cache.state
    original = (state._adjacency.copy(), state._lengths.copy(), state.version)
    moves = [(local, values * 1.1) for _, local, values, _ in selected]
    combined = cache.materialize_batch(moves)
    np.testing.assert_array_equal(state._adjacency, original[0])
    np.testing.assert_array_equal(state._lengths, original[1])
    assert state.version == original[2] and not state._trial
    sequential = NNIState(cache.tree)
    for local, values in moves:
        proposal = sequential.proposal(local.u, local.v, local.clades, local.order)
        with sequential.trial(proposal, values, commit=True):
            pass
    expected = sequential.materialize()
    assert combined.get_topology_id() == expected.get_topology_id()
    names = sorted(combined.get_tip_labels())
    np.testing.assert_allclose(
        combined.distance.get_tip_distance_matrix(df=True).loc[names, names],
        expected.distance.get_tip_distance_matrix(df=True).loc[names, names],
        rtol=0,
        atol=1e-14,
    )
    assert all(child.up is node for node in combined for child in node.children)
    assert set(combined.get_tip_labels()) == set(cache.tree.get_tip_labels())


def test_failures_restore_all_state(monkeypatch):
    """Reject overlapping, stale and invalid edits; roll back partial application."""
    cache, selected = batch_problem()
    state = cache.state
    moves = [(local.proposal, values) for _, local, values, _ in selected]
    before = state._adjacency.copy(), state._lengths.copy(), state.version
    invalid = [
        [],
        [moves[0], moves[0]],
        [(replace(moves[0][0], version=99), moves[0][1])],
        [moves[0], (moves[1][0], np.full(5, np.nan))],
    ]
    for batch in invalid:
        with pytest.raises(ToytreeError):
            with state.trial_batch(batch):
                pytest.fail("invalid batch accepted")
    with pytest.raises(RuntimeError, match="injected"):
        with state.trial_batch(moves):
            with pytest.raises(ToytreeError, match="nested"):
                with state.trial_batch(moves):
                    pass
            raise RuntimeError("injected")
    original = state.proposal
    calls = 0

    def broken(*args, **kwargs):
        nonlocal calls
        calls += 1
        # Validation visits every edit, then application revalidates twice.
        if calls == len(moves) + 3:
            raise ToytreeError("injected partial apply")
        return original(*args, **kwargs)

    monkeypatch.setattr(state, "proposal", broken)
    with pytest.raises(ToytreeError, match="partial apply"):
        with state.trial_batch(moves):
            pass
    np.testing.assert_array_equal(state._adjacency, before[0])
    np.testing.assert_array_equal(state._lengths, before[1])
    assert state.version == before[2] and not state._trial


@pytest.mark.parametrize("strategy", ["checked", "screen"])
def test_search_batch_and_quality(monkeypatch, strategy):
    """Batch verified moves without changing inputs or inferring support."""
    pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", strategy)
    monkeypatch.setenv("TOYTREE_NNI_BATCHING", "compatible")
    truth, alignment, model = problem()
    start = truth.mod.move_nni_n(n=3, mode="walk", seed=11)
    original = start.write(dist_formatter="%.17g")
    result = toytree.infer.search_sequence_tree(
        start, alignment, model=model, full=True, max_rounds=10
    )
    assert not result["errors"]
    assert start.write(dist_formatter="%.17g") == original
    assert (result["history"].status == "accepted_batch").any()
    assert result["accepted_moves"] == int(result["history"].accepted.sum())
    assert result["tree"].get_topology_id() == truth.get_topology_id()
    accepted = (
        result["history"][result["history"].accepted]
        .groupby("round")
        .refitted_log_likelihood.first()
        .to_numpy()
    )
    assert np.all(np.diff(np.r_[result["initial_log_likelihood"], accepted]) > 0)
    score = toytree.infer.sequence_tree_loglikelihood(
        result["tree"], alignment, model=model
    )
    assert score == pytest.approx(result["log_likelihood"], abs=1e-7)


@pytest.mark.parametrize("budget", [2, 100])
@pytest.mark.parametrize("failure", ["refit", "score", "nonfinite"])
def test_batch_fallback_and_refit_budget(monkeypatch, failure, budget):
    """Discard failed batch work and preserve the verified incumbent at budget."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import sequence_search as module

    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "screen")
    monkeypatch.setenv("TOYTREE_NNI_BATCHING", "compatible")
    truth, alignment, model = problem()
    start = truth.mod.move_nni_n(n=3, mode="walk", seed=11)
    original_materialize = EdgeLikelihoodCache.materialize_batch
    original_fit = module.fit_sequence_tree
    original_score = module.sequence_tree_loglikelihood
    batches = []

    def materialize(cache, moves):
        candidate = original_materialize(cache, moves)
        batches.append(candidate)
        return candidate

    def refit(candidate, *args, **kwargs):
        if any(candidate is tree for tree in batches):
            if failure == "refit":
                raise ToytreeError("injected batch failure")
            result = original_fit(candidate, *args, **kwargs)
            if failure == "score":
                result["log_likelihood"] += 1
            return result
        return original_fit(candidate, *args, **kwargs)

    def score(candidate, *args, **kwargs):
        if failure == "nonfinite" and any(candidate is tree for tree in batches):
            return np.nan
        return original_score(candidate, *args, **kwargs)

    monkeypatch.setattr(EdgeLikelihoodCache, "materialize_batch", materialize)
    monkeypatch.setattr(module, "fit_sequence_tree", refit)
    monkeypatch.setattr(module, "sequence_tree_loglikelihood", score)
    with warnings.catch_warnings(record=True) as caught:
        result = module.search_sequence_tree(
            start, alignment, model=model, max_refits=budget, full=True
        )
    assert batches
    if budget == 2:
        assert result["full_refits"] == 2 and result["stop_reason"] == "max_refits"
        assert caught
    else:
        assert result["full_refits"] < budget and not result["errors"]
        assert result["tree"].get_topology_id() == truth.get_topology_id()
    assert not (result["history"].status == "accepted_batch").any()
    expected = original_score(result["tree"], alignment, model=model)
    assert expected == pytest.approx(result["log_likelihood"], abs=1e-7)
    assert result["log_likelihood"] >= result["initial_log_likelihood"] - 1e-7
    if budget == 2:
        assert result["accepted_moves"] == (1 if failure == "nonfinite" else 0)
    else:
        assert result["accepted_moves"] > 0


def test_batches_keep_terminal_neighbor_audit(monkeypatch):
    """Retain full-neighbor completion claims only after actual audited refits."""
    pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "screen")
    monkeypatch.setenv("TOYTREE_NNI_BATCHING", "compatible")
    truth, alignment, model = problem()
    start = truth.mod.move_nni_n(n=3, mode="walk", seed=11)
    result = toytree.infer.search_sequence_tree(
        start,
        alignment,
        model=model,
        full=True,
        verify_neighbors=True,
        max_refits=200,
        max_rounds=10,
    )
    assert result["neighborhood_verified"] and not result["errors"]
    final = result["history"][result["history"]["round"] == result["rounds"]]
    assert len(final) == 2 * (truth.ntips - 3)
    assert np.isfinite(final.refitted_log_likelihood).all()
    assert (final.refitted_log_likelihood <= result["log_likelihood"] + 1e-6).all()


def test_materialization_failure_and_foreign_cache(monkeypatch):
    """Roll back when tree construction raises and reject foreign ownership."""
    cache, selected = batch_problem()
    moves = [(local, lengths) for _, local, lengths, _ in selected]
    before = (
        cache.state._adjacency.copy(),
        cache.state._lengths.copy(),
        cache.state.version,
    )

    def broken():
        raise ToytreeError("materialization failure")

    monkeypatch.setattr(cache.state, "materialize", broken)
    with pytest.raises(ToytreeError, match="materialization failure"):
        cache.materialize_batch(moves)
    np.testing.assert_array_equal(cache.state._adjacency, before[0])
    np.testing.assert_array_equal(cache.state._lengths, before[1])
    assert cache.state.version == before[2]
    cache._assert_current()
    other, _ = batch_problem()
    with pytest.raises(ToytreeError, match="different likelihood cache"):
        other.materialize_batch(moves)
