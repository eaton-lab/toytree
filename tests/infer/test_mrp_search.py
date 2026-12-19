"""Independent checks of compact search moves and conditional scores."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.trees._mrp_search import (
    Search,
    nni_candidates,
    pattern_scores,
    spr_proposals,
    to_tree,
    topology_key,
)
from toytree.infer.src.trees.mrp import _MRPScorer


def test_compact_moves_match_reference():
    """Check keys, graph structure, and scores independently."""
    for seed in range(8):
        sources = [toytree.rtree.unittree(12, seed=seed + i) for i in range(3)]
        sources[1] = sources[1].mod.prune(*sources[1].get_tip_labels()[:8])
        scorer = _MRPScorer(toytree.infer.get_mrp_matrix(sources))
        search = Search(scorer, np.random.default_rng(seed), 10000, None, 10)
        graph = search.start("random")
        key = topology_key(graph, 12)
        for candidate_key, vector, factory in nni_candidates(graph, search.tips, key):
            trial = factory()
            assert topology_key(trial, 12) == candidate_key
            assert int(vector @ scorer.weights) == scorer.score(
                to_tree(trial, scorer.labels)
            )
        for trial in spr_proposals(graph, search.rng, 30):
            assert sum(map(len, trial.values())) == 2 * (len(trial) - 1)
            assert all(n in trial[c] for n in trial for c in trial[n])
            tree = to_tree(trial, scorer.labels)
            assert tree.ntips == 12
            assert int(
                pattern_scores(trial, search.tips) @ scorer.weights
            ) == scorer.score(tree)


def test_budgets_and_original_ratchet_scores():
    """Retain correctly scored complete trees even under tiny budgets."""
    trees = [toytree.rtree.unittree(10, seed=i) for i in range(4)]
    with pytest.warns(UserWarning):
        fit = toytree.infer.mrp_supertree(
            trees, seed=3, max_evaluations=100, nstarts=4, full=True
        )
    assert len(fit["start_results"]) == 4
    assert fit["evaluations"] <= 100
    scorer = _MRPScorer(toytree.infer.get_mrp_matrix(trees))
    assert all(scorer.score(t) == fit["score"] for t in fit["best_trees"])
    with pytest.warns(UserWarning):
        timed = toytree.infer.mrp_supertree(trees, max_time=1e-9, full=True)
    assert timed["stopping_reason"] == "time_budget"
    assert scorer.score(timed["tree"]) == timed["score"]


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(ratchet_iterations=-1),
        dict(spr_candidates=True),
        dict(max_time=float("nan")),
        dict(max_trees=0),
        dict(start_method="bad"),
    ],
)
def test_options(kwargs):
    """Reject invalid search controls."""
    with pytest.raises(toytree.utils.ToytreeError):
        toytree.infer.mrp_supertree([toytree.rtree.unittree(5)], **kwargs)


def test_directional_scores_all_missing_patterns():
    """Compare all three-state tip patterns against the PCM scorer."""
    from itertools import product

    import pandas as pd

    matrix = pd.DataFrame(list(product([0, 1, None], repeat=5))).T.astype("Int8")
    matrix.index = list("abcde")
    scorer = _MRPScorer(matrix)
    search = Search(scorer, np.random.default_rng(1), 10000, None, 5)
    graph = search.start("random")
    for _, vector, factory in nni_candidates(
        graph, search.tips, topology_key(graph, 5)
    ):
        assert int(vector @ scorer.weights) == scorer.score(
            to_tree(factory(), scorer.labels)
        )


def test_tied_retention_cap():
    """Disclose truncation without changing the original objective."""
    sources = toytree.mtree(["((a,b),(c,d));", "((a,c),(b,d));"])
    fit = toytree.infer.mrp_supertree(sources, seed=7, max_trees=1, full=True)
    assert fit["score"] == 3
    assert len(fit["best_trees"]) == 1
    assert fit["best_trees_encountered"] == 2
    assert fit["best_trees_truncated"]
