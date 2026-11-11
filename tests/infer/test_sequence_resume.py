"""Independent uninterrupted comparisons and fine-grained continuation checks."""

import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.infer.src.search._sequence_resume import SearchSession


def quiet(call, *args, **kwargs):
    """Ignore expected boundary warnings when inspecting reports."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return call(*args, **kwargs)


@pytest.mark.parametrize("audit", [False, True])
@pytest.mark.parametrize("n", [4, 6, 8])
def test_chunked_matches_uninterrupted_search(n, audit):
    """Pause at individual proposals/refits and recover identical ordered work."""
    truth = toytree.rtree.baltree(n, treeheight=0.3).unroot()
    alignment = truth.pcm.simulate_sequence_alignment(
        200, seed=18, return_type="alignment"
    )
    start = toytree.rtree.random_topology(n, names=alignment.names, seed=51).unroot()
    for node in start[:-1]:
        node._dist = 0.1
    start._update()
    before = start.write()
    options = dict(verify_neighbors=audit)
    ordinary = quiet(
        toytree.infer.search_sequence_tree,
        start,
        alignment,
        max_rounds=100,
        max_evaluations=10000,
        max_refits=10000,
        full=True,
        **options,
    )
    session = SearchSession(start, alignment, **options)
    chunks = []
    for _ in range(500):
        result = session.advance(max_evaluations=1, max_refits=1, max_rounds=1)
        chunks.append(result)
        if result["stop_reason"] not in ("max_evaluations", "max_refits", "max_rounds"):
            break
    else:
        pytest.fail("Continuation failed to terminate")
    session.close()
    assert result["stop_reason"] == ordinary["stop_reason"]
    assert result["log_likelihood"] == ordinary["log_likelihood"]
    pd.testing.assert_frame_equal(result["history"], ordinary["history"])
    for key in (
        "proposals",
        "full_refits",
        "accepted_moves",
        "rounds",
        "local_likelihood_evaluations",
        "full_likelihood_checks",
    ):
        assert sum(c[key] for c in chunks) == ordinary[key]
    assert start.write() == before
    assert result["tree"].get_topology_id() == ordinary["tree"].get_topology_id()
    # Snapshots must remain stable after later resumes mutate live history rows.
    assert not chunks[0]["history"].accepted.any()
    score = toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment)
    assert score == pytest.approx(result["log_likelihood"], abs=1e-8)


def test_round_boundary_has_no_repeated_initial_fit_or_randomness():
    """Resuming a completed improving round pays only for new candidates."""
    truth = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = truth.pcm.simulate_sequence_alignment(
        500, seed=21, return_type="alignment"
    )
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    session = SearchSession(wrong, alignment, verify_neighbors=True)
    first = session.advance(max_evaluations=100, max_refits=100, max_rounds=1)
    assert first["stop_reason"] == "max_rounds"
    assert first["accepted_moves"] == 1
    second = session.advance(max_evaluations=100, max_refits=100, max_rounds=1)
    assert second["full_refits"] == 2  # two audited neighbors; no initial refit
    assert second["search_complete"]
    assert second["accepted_moves"] == 0
    session.close()


def test_zero_allowances_keep_pending_scan_and_unknown_sites():
    """A pause consumes no work and restores unknown sites only in snapshots."""
    tree = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    data = tree.pcm.simulate_sequence_alignment(80, seed=12, return_type="dict")
    data = {name: seq + "NN" for name, seq in data.items()}
    session = SearchSession(tree, data)
    a = session.advance(max_evaluations=0, max_refits=1, max_rounds=1)
    b = session.advance(max_evaluations=0, max_refits=0, max_rounds=1)
    assert b["full_refits"] == b["proposals"] == 0
    assert session.pending
    assert len(a["best_fit"]["site_log_likelihoods"]) == 82
    np.testing.assert_array_equal(a["best_fit"]["site_log_likelihoods"].iloc[-2:], 0)
    # Caller mutations cannot change retained branch lengths or the alignment.
    a["tree"][0]._dist = 9
    c = session.advance(max_evaluations=10, max_refits=10, max_rounds=10)
    assert c["tree"][0].dist != 9
    assert len(c["best_fit"]["site_log_likelihoods"]) == 82
    session.close()


@pytest.mark.parametrize("stage", ["local", "refit"])
def test_paused_failures_match_uninterrupted_and_charge_once(monkeypatch, stage):
    """A pending failed operation runs once and retains its verified incumbent."""
    from toytree.infer.src.search import _sequence_resume as module
    from toytree.infer.src.search._sequence_nni import LocalNNI

    tree = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = tree.pcm.simulate_sequence_alignment(100, seed=18)
    real = LocalNNI.fit if stage == "local" else module.fit_sequence_tree
    counts = []

    def failure(*args, **kwargs):
        counts.append(1)
        if len(counts) == (1 if stage == "local" else 2):
            raise toytree.utils.ToytreeError("injected numerical failure")
        return real(*args, **kwargs)

    if stage == "local":
        monkeypatch.setattr(LocalNNI, "fit", failure)
    else:
        monkeypatch.setattr(module, "fit_sequence_tree", failure)
    snapshots = []
    for chunked in (False, True):
        counts.clear()
        session = SearchSession(tree, alignment, verify_neighbors=True)
        results = []
        for _ in range(20):
            result = session.advance(
                max_evaluations=1 if chunked else 100,
                max_refits=1 if chunked else 100,
                max_rounds=10,
            )
            results.append(result)
            if result["stop_reason"] == "numerical_failure":
                break
        else:
            pytest.fail("Failure was not reported")
        assert len(counts) == (1 if stage == "local" else 2)
        snapshots.append((result, sum(r["full_refits"] for r in results)))
        session.close()
    assert snapshots[0][1] == snapshots[1][1] == (1 if stage == "local" else 2)
    assert snapshots[0][0]["errors"] == snapshots[1][0]["errors"]
    pd.testing.assert_frame_equal(
        snapshots[0][0]["history"], snapshots[1][0]["history"]
    )


def test_mixture_and_uncertain_data_resume_identically():
    """Prepared partial observations and category caches survive pauses safely."""
    tree = toytree.rtree.baltree(6, treeheight=0.3).unroot()
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)
    data = tree.pcm.simulate_sequence_alignment(
        150, seed=55, rate_mixture=mixture, return_type="dict"
    )
    name = next(iter(data))
    data[name] = "RNY?" + data[name][4:]
    alignment = toytree.Alignment(data)
    outputs = []
    for limit in (1000, 1):
        session = SearchSession(
            tree, alignment, rate_mixture=mixture, verify_neighbors=True
        )
        for _ in range(100):
            result = session.advance(
                max_evaluations=limit, max_refits=limit, max_rounds=10
            )
            if (
                result["search_complete"]
                or result["stop_reason"] == "numerical_failure"
            ):
                break
        outputs.append(result)
        session.close()
    assert outputs[0]["search_complete"]
    assert outputs[0]["log_likelihood"] == outputs[1]["log_likelihood"]
    pd.testing.assert_frame_equal(outputs[0]["history"], outputs[1]["history"])


@pytest.mark.parametrize("refits", [0, 1, 10])
@pytest.mark.parametrize("fail", [False, True])
def test_final_partial_scan_verifies_without_new_proposals(refits, fail, monkeypatch):
    """Global finalization spends only remaining fits and never certifies a scan."""
    truth = toytree.rtree.baltree(8, treeheight=0.3).unroot()
    alignment = truth.pcm.simulate_sequence_alignment(200, seed=18)
    start = toytree.rtree.random_topology(8, names=alignment.names, seed=51).unroot()
    for node in start[:-1]:
        node._dist = 0.1
    start._update()
    before = start.write()
    session = SearchSession(start, alignment, verify_neighbors=True)
    paused = session.advance(max_evaluations=5, max_refits=1)
    assert paused["history"].local_log_likelihood.max() > paused["log_likelihood"]
    if fail:
        from toytree.infer.src.search import _sequence_resume as module

        def failed_refit(*args, **kwargs):
            raise toytree.utils.ToytreeError("final refit failed")

        monkeypatch.setattr(module, "fit_sequence_tree", failed_refit)
    final = session.advance(
        max_evaluations=0,
        max_refits=0,
        finalize_proposals=True,
        final_refits=refits,
    )
    assert final["proposals"] == 0
    assert final["full_refits"] <= refits
    assert not final["search_complete"]
    assert not final["neighborhood_verified"]
    assert final["log_likelihood"] >= paused["log_likelihood"]
    if fail and refits:
        assert final["stop_reason"] == "numerical_failure"
        assert final["full_refits"] == 1
        assert final["errors"] == ["final refit failed"]
        assert final["log_likelihood"] == paused["log_likelihood"]
    elif refits:
        assert final["accepted_moves"] == 1
        assert final["full_refits"] == 1
        assert final["stop_reason"] == "max_evaluations"
    else:
        assert final["log_likelihood"] == paused["log_likelihood"]
    assert not paused["history"].accepted.any()
    assert start.write() == before
    score = toytree.infer.sequence_tree_loglikelihood(final["tree"], alignment)
    assert score == pytest.approx(final["log_likelihood"], abs=1e-8)
    session.close()


def test_final_reserve_also_applies_at_exact_scan_boundary():
    """Finishing a scan exactly at the limit must not strand the fit reserve."""
    truth = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = truth.pcm.simulate_sequence_alignment(500, seed=21)
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    session = SearchSession(wrong, alignment, verify_neighbors=True)
    result = session.advance(
        max_evaluations=2,
        max_refits=1,
        finalize_proposals=True,
        final_refits=1,
    )
    assert result["proposals"] == 2
    assert result["full_refits"] == 2
    assert result["accepted_moves"] == 1
    assert not result["search_complete"]
    assert result["stop_reason"] == "max_evaluations"
    session.close()
