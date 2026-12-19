"""Frozen first-pass search loop; not a supported inference API."""

import warnings
from numbers import Integral
from typing import Iterable

import numpy as np

from toytree.core import MultiTree, ToyTree
from toytree.infer.src.trees.mrp import (
    _MRPScorer,
    _random_addition,
    _star,
    _unit_tree,
    _validate_coverage,
    get_mrp_matrix,
)
from toytree.utils import ToytreeError


def mrp_supertree(
    trees: MultiTree | Iterable[ToyTree],
    *,
    nstarts: int = 10,
    seed: int | np.random.Generator | None = None,
    max_evaluations: int = 10000,
    full: bool = False,
) -> ToyTree | dict:
    """Frozen first-pass search for development benchmarks only."""
    for name, value in (("nstarts", nstarts), ("max_evaluations", max_evaluations)):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
            or value < 1
        ):
            raise ToytreeError(f"{name} must be a positive integer.")
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    rng = np.random.default_rng(seed)
    matrix = get_mrp_matrix(trees)
    labels = list(matrix.index)
    if matrix.shape[1] == 0:
        tree = _unit_tree(_star(labels))
        result = dict(
            tree=tree,
            score=0,
            best_trees=MultiTree([tree.copy()]),
            completed_starts=0,
            evaluations=0,
            stopping_reason="no_informative_characters",
            start_results=[],
        )
        return result if full else tree
    _validate_coverage(matrix)
    scorer = _MRPScorer(matrix)
    cache, best_trees, records = {}, {}, []
    best_score = float("inf")

    def evaluate(tree):
        nonlocal best_score, best_trees
        identity = tree.get_topology_id()
        if identity in cache:
            return cache[identity]
        if len(cache) >= max_evaluations:
            return None
        score = cache[identity] = scorer.score(tree)
        if score < best_score:
            best_score, best_trees = score, {}
        if score == best_score:
            best_trees[identity] = tree.copy()
        return score

    completed, exhausted = 0, False
    for _ in range(nstarts):
        tree = _random_addition(labels, rng)
        score = evaluate(tree)
        if score is None:
            exhausted = True
            break
        record = dict(initial_score=score, final_score=score, moves=0, completed=False)
        while True:
            candidate, candidate_score = tree, score
            for neighbor in tree.mod.iter_nni_n(n=1, order="sorted"):
                value = evaluate(neighbor)
                if value is None:
                    exhausted = True
                    break
                if value < candidate_score:
                    candidate, candidate_score = neighbor, value
            if exhausted:
                break
            if candidate_score == score:
                record["completed"] = True
                completed += 1
                break
            tree, score = candidate, candidate_score
            record["moves"] += 1
            record["final_score"] = score
        records.append(record)
        if exhausted:
            break
    winners = [_unit_tree(best_trees[key]) for key in sorted(best_trees)]
    result = dict(
        tree=winners[0].copy(),
        score=int(best_score),
        best_trees=MultiTree(winners),
        completed_starts=completed,
        evaluations=len(cache),
        stopping_reason="evaluation_budget" if exhausted else "nni_local_optima",
        start_results=records,
    )
    if exhausted:
        warnings.warn(
            "MRP evaluation budget exhausted before all requested starts completed; "
            "returning the best encountered tree.",
            UserWarning,
            stacklevel=2,
        )
    return result if full else result["tree"]
