"""Exhaustive small-tree recovery study and bounded practical benchmarks."""

import json
import warnings
from pathlib import Path
from time import perf_counter

import numpy as np
from first_pass_reference import mrp_supertree

import toytree
from toytree.infer.src.trees.mrp import _MRPScorer

HERE = Path(__file__).resolve().parent


def make_sources(ntips, seed):
    """Combine a full tree with four overlapping, conflicting subtrees."""
    labels = list("abcdef") if ntips == 6 else [f"t{i:02}" for i in range(ntips)]
    rng = np.random.default_rng(seed)
    result = []
    for index in range(5):
        tree = toytree.rtree.unittree(ntips, seed=seed * 10 + index)
        for node, label in zip(tree[: tree.ntips], rng.permutation(labels)):
            node.name = label
        if index:
            selected = sorted(
                rng.choice(labels, max(4, int(ntips * 0.7)), replace=False)
            )
            tree = tree.mod.prune(*selected)
        result.append(tree)
    return result


def run():
    """Record exact optima, heuristic success, budgets, and wall times."""
    reference = json.loads((HERE / "references.json").read_text())
    candidates = [toytree.tree(n) for n in reference["trees"]]
    exact = []
    for seed in range(20):
        sources = make_sources(6, seed)
        scorer = _MRPScorer(toytree.infer.get_mrp_matrix(sources))
        scores = [scorer.score(t) for t in candidates]
        optimum = min(scores)
        for starts in [1, 10]:
            begin = perf_counter()
            fit = mrp_supertree(sources, nstarts=starts, seed=seed, full=True)
            exact.append(
                dict(
                    seed=seed,
                    nstarts=starts,
                    optimum=optimum,
                    optimal_topologies=scores.count(optimum),
                    score=fit["score"],
                    gap=fit["score"] - optimum,
                    evaluations=fit["evaluations"],
                    seconds=perf_counter() - begin,
                )
            )
    benchmarks = []
    for ntips in [10, 20, 30]:
        sources = make_sources(ntips, 52)
        begin = perf_counter()
        with warnings.catch_warnings(record=True) as alerts:
            fit = mrp_supertree(
                sources, nstarts=3, seed=13, max_evaluations=2000, full=True
            )
        benchmarks.append(
            dict(
                ntips=ntips,
                characters=toytree.infer.get_mrp_matrix(sources).shape[1],
                score=fit["score"],
                seconds=perf_counter() - begin,
                evaluations=fit["evaluations"],
                completed_starts=fit["completed_starts"],
                stopping_reason=fit["stopping_reason"],
                warnings=len(alerts),
            )
        )
    result = dict(exhaustive=exact, benchmarks=benchmarks)
    (HERE / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    for starts in [1, 10]:
        rows = [r for r in exact if r["nstarts"] == starts]
        print(
            "starts",
            starts,
            "global optimum hits",
            sum(r["gap"] == 0 for r in rows),
            "of",
            len(rows),
            "max gap",
            max(r["gap"] for r in rows),
        )
    print(json.dumps(benchmarks, indent=2))


if __name__ == "__main__":
    run()
