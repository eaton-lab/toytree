"""Budget accounting and failure safety of the frozen adaptive experiment."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from test_sequence_perturb import quiet

import toytree
from toytree.infer.src.search import _sequence_adaptive as policy


def mock_search(monkeypatch, search):
    """Inject scheduler outcomes without using the numerical state engine."""

    class FakeSession:
        pending = False

        def __init__(self, candidate, alignment, **options):
            self.candidate, self.alignment, self.options = candidate, alignment, options

        def advance(self, **options):
            return search(self.candidate, self.alignment, **self.options, **options)

        def close(self):
            pass

    monkeypatch.setattr(policy, "SearchSession", FakeSession)


def fake_result(tree, score, *, moves=1, stop="max_evaluations", p=3, f=1):
    """Simulate search outcomes to independently exercise scheduling decisions."""
    return dict(
        tree=tree.copy(),
        log_likelihood=score,
        accepted_moves=moves,
        proposals=p,
        full_refits=f,
        stop_reason=stop,
        errors=[],
        search_complete=stop == "no_improving_refitted_nni",
    )


@pytest.fixture
def tree():
    """Provide an owned binary quartet."""
    return toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")


def test_continue_doubles_then_stall_restarts(tree, monkeypatch):
    """Check doubling, cap reset, and completed continuation chains."""
    calls = []

    def search(candidate, alignment, **opts):
        calls.append(opts)
        return fake_result(
            candidate,
            [-10, -9, -8, -8][len(calls) - 1],
            stop=("max_evaluations" if len(calls) < 3 else "no_improving_refitted_nni"),
        )

    mock_search(monkeypatch, search)
    out = policy._adaptive_search(
        tree,
        None,
        max_evaluations=100,
        max_refits=40,
        n_perturbations=1,
        seed=12,
        max_evaluations_per_attempt=10,
        max_refits_per_attempt=2,
    )
    assert [r["max_evaluations"] for r in calls] == [10, 20, 40, 10]
    assert [r["max_refits"] for r in calls] == [2, 4, 8, 2]
    assert out["attempts"].kind.tolist() == [
        "initial",
        "continuation",
        "continuation",
        "perturbation",
    ]
    assert out["attempts"].start.tolist() == [0, 0, 0, 1]
    assert out["complete"]
    assert out["proposals"] == 12 and out["full_refits"] == 4
    assert out["perturbation_moves"] == 3


@pytest.mark.parametrize(
    "moves,stop",
    [
        (0, "max_evaluations"),
        (0, "max_refits"),
        (1, "numerical_failure"),
        (1, "no_improving_refitted_nni"),
    ],
)
def test_no_continuation_without_capped_topology_progress(
    tree, monkeypatch, moves, stop
):
    """Require unfinished topology progress rather than branch fitting alone."""
    mock_search(
        monkeypatch,
        lambda t, a, **kw: fake_result(t, -10, moves=moves, stop=stop),
    )
    out = policy._adaptive_search(
        tree, None, max_evaluations=30, max_refits=10, n_perturbations=1, seed=3
    )
    assert out["attempts"].kind.tolist() == ["initial", "perturbation"]


def test_worse_challenger_does_not_get_continuation(tree, monkeypatch):
    """Do not continue a rising challenger that remains below the incumbent."""
    # Explicit outcomes avoid basing this decision on a scheduler implementation.
    calls = []

    def search(t, a, **kw):
        calls.append(1)
        return fake_result(
            t,
            -10 if len(calls) == 1 else -11,
            stop="no_improving_refitted_nni" if len(calls) == 1 else "max_evaluations",
        )

    mock_search(monkeypatch, search)
    out = policy._adaptive_search(
        tree, None, max_evaluations=30, max_refits=10, n_perturbations=1, seed=3
    )
    assert len(calls) == 2
    assert out["log_likelihood"] == -10
    assert not out["complete"]


@pytest.mark.parametrize("failure_at", [1, 2])
def test_later_failure_keeps_incumbent_and_charges_fit(tree, monkeypatch, failure_at):
    """Count failed initial fits while preserving the verified fallback."""
    calls = []

    def search(t, a, **kw):
        calls.append(1)
        if len(calls) == failure_at:
            raise toytree.utils.ToytreeError("injected failure")
        return fake_result(t, -10, moves=0, stop="no_improving_refitted_nni")

    mock_search(monkeypatch, search)
    if failure_at == 1:
        with pytest.raises(toytree.utils.ToytreeError, match="injected"):
            policy._adaptive_search(tree, None, max_evaluations=30, max_refits=10)
        return
    out = policy._adaptive_search(
        tree, None, max_evaluations=30, max_refits=10, n_perturbations=1
    )
    assert out["log_likelihood"] == -10
    assert out["full_refits"] == 2
    assert not out["complete"]
    assert out["attempts"].iloc[-1].error == "injected failure"


@pytest.mark.parametrize("p,f", [(0, 1), (1, 2), (4, 3), (20, 8)])
def test_actual_search_budget_rescore_and_ownership(tree, p, f):
    """Check actual search scores, budgets, ownership, and seeded walks."""
    aln = tree.pcm.simulate_sequence_alignment(100, seed=18, return_type="alignment")
    before = tree.write()
    args = dict(
        max_evaluations=p,
        max_refits=f,
        n_perturbations=2,
        max_evaluations_per_attempt=2,
        max_refits_per_attempt=2,
        verify_neighbors=True,
        seed=4,
    )
    out = quiet(policy._adaptive_search, tree, aln, **args)
    again = quiet(policy._adaptive_search, tree, aln, **args)
    assert out["proposals"] <= p and out["full_refits"] <= f
    assert out["proposals"] == out["attempts"].proposals.sum()
    assert out["full_refits"] == out["attempts"].full_refits.sum()
    score = toytree.infer.sequence_tree_loglikelihood(out["tree"], aln)
    assert score == pytest.approx(out["log_likelihood"], abs=1e-7)
    assert again["attempts"].walk.tolist() == out["attempts"].walk.tolist()
    assert (np.diff(out["attempts"].best_log_likelihood) >= 0).all()
    assert tree.write() == before and tree is not out["tree"]


def test_replay_chunks_with_retained_sessions(tree):
    """Reconstruct every candidate and reproduce its fit outside the scheduler."""
    aln = tree.pcm.simulate_sequence_alignment(500, seed=21, return_type="alignment")
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    out = quiet(
        policy._adaptive_search,
        wrong,
        aln,
        max_evaluations=40,
        max_refits=40,
        n_perturbations=1,
        seed=12,
        max_rounds=1,
        verify_neighbors=True,
    )
    assert "continuation" in out["attempts"].kind.tolist()
    rng = np.random.default_rng(12)
    best = None
    session = None
    for i, row in out["attempts"].iterrows():
        candidate = wrong
        if row.kind == "perturbation":
            candidate = best["tree"].copy()
            walk = []
            for _ in range(3):
                neighbors = list(toytree.mod.iter_nni_n(candidate, order="sorted"))
                candidate = neighbors[int(rng.integers(len(neighbors)))]
                walk.append(candidate.get_topology_id())
            assert tuple(walk) == row.walk
        if row.kind != "continuation":
            if session is not None:
                session.close()
            session = policy.SearchSession(candidate, aln, verify_neighbors=True)
        fitted = session.advance(
            max_evaluations=int(row.proposal_limit),
            max_refits=int(row.refit_limit),
            max_rounds=1,
        )
        assert fitted["log_likelihood"] == pytest.approx(row.log_likelihood, abs=1e-8)
        assert fitted["proposals"] == row.proposals
        assert fitted["full_refits"] == row.full_refits
        if best is None or fitted["log_likelihood"] > best["log_likelihood"] + 1e-6:
            best = fitted
    session.close()
    assert best["log_likelihood"] == pytest.approx(out["log_likelihood"], abs=1e-8)


@pytest.mark.parametrize("allocation", [None, True, 1, "unknown", np.array(["fixed"])])
def test_public_invalid_allocation(tree, allocation):
    """Reject invalid policy selection before starting fits."""
    with pytest.raises(toytree.utils.ToytreeError, match="allocation"):
        toytree.infer.search_sequence_tree_perturb(tree, None, allocation=allocation)


@pytest.mark.parametrize(
    "key", ["max_evaluations_per_attempt", "max_refits_per_attempt"]
)
def test_adaptive_rejects_fixed_caps(tree, key):
    """Never silently exceed an explicitly supplied maximum per-attempt cap."""
    with pytest.raises(toytree.utils.ToytreeError, match="Omit per-attempt caps"):
        toytree.infer.search_sequence_tree_perturb(
            tree, None, allocation="adaptive", **{key: 2}
        )


def test_round_continuation_saves_initial_refit(tree):
    """On a complete-round boundary, retain score while eliminating the restart fit."""
    spec = importlib.util.spec_from_file_location(
        "frozen_adaptive",
        Path(__file__).parents[2] / "validation/adaptive_search/policy.py",
    )
    frozen = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, frozen)
    aln = tree.pcm.simulate_sequence_alignment(500, seed=21, return_type="alignment")
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    opts = dict(
        n_perturbations=0,
        max_evaluations=40,
        max_refits=40,
        max_rounds=1,
        seed=12,
        verify_neighbors=True,
    )
    before = quiet(frozen.adaptive_search, wrong, aln, **opts)
    after = quiet(
        toytree.infer.search_sequence_tree_perturb,
        wrong,
        aln,
        allocation="adaptive",
        full=True,
        **opts,
    )
    assert after["log_likelihood"] == pytest.approx(before["log_likelihood"], abs=1e-7)
    assert after["full_refits"] == before["full_refits"] - 1
    assert after["best_result"]["neighborhood_verified"]


def test_default_matches_frozen_perturbation(tree):
    """Preserve the existing fixed strategy and its ordered result table."""
    spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._frozen_perturb",
        Path(__file__).parents[2]
        / "validation/adaptive_search/reference_sequence_perturb.py",
    )
    frozen = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, frozen)
    aln = tree.pcm.simulate_sequence_alignment(100, seed=21, return_type="alignment")
    opts = dict(
        n_perturbations=2,
        max_evaluations=40,
        max_refits=40,
        max_evaluations_per_attempt=8,
        max_refits_per_attempt=10,
        seed=12,
        full=True,
    )
    before = quiet(frozen.search_sequence_tree_perturb, tree, aln, **opts)
    after = quiet(toytree.infer.search_sequence_tree_perturb, tree, aln, **opts)
    pd.testing.assert_frame_equal(before["attempts"], after["attempts"])
    for key in [
        "log_likelihood",
        "proposals",
        "full_refits",
        "perturbation_moves",
        "best_attempt",
        "stop_reason",
        "complete",
    ]:
        assert before[key] == after[key]


def test_completed_final_chunk_at_exact_total_limit(tree):
    """Report completion if the last requested check uses exactly its allowance."""
    aln = tree.pcm.simulate_sequence_alignment(500, seed=21, return_type="alignment")
    out = quiet(
        toytree.infer.search_sequence_tree_perturb,
        tree,
        aln,
        allocation="adaptive",
        n_perturbations=0,
        max_evaluations=2,
        max_refits=3,
        full=True,
    )
    assert out["complete"] and out["stop_reason"] == "attempts_finished"
    assert out["proposals"] == 2 and out["full_refits"] == 3
    ordinary = quiet(
        toytree.infer.search_sequence_tree_perturb,
        tree,
        aln,
        allocation="adaptive",
        n_perturbations=0,
        max_evaluations=2,
        max_refits=3,
    )
    assert isinstance(ordinary, toytree.ToyTree)
    assert ordinary is not tree


def test_large_numpy_allowances_do_not_overflow_on_doubling(tree, monkeypatch):
    """Keep continuation allowances positive for valid large integer controls."""
    calls = []

    def search(t, a, **kw):
        calls.append(kw)
        assert kw["max_evaluations"] > 0 and kw["max_refits"] > 0
        return fake_result(
            t,
            -10 + len(calls),
            stop=("max_rounds" if len(calls) < 4 else "no_improving_refitted_nni"),
        )

    mock_search(monkeypatch, search)
    limit = np.iinfo(np.int64).max
    out = policy._adaptive_search(
        tree,
        None,
        max_evaluations=np.int64(limit),
        max_refits=np.int64(limit),
        n_perturbations=0,
    )
    assert len(calls) == 4 and out["complete"]
