"""Check new defaults against all 105 six-taxon topologies."""

import json
from pathlib import Path

from study import make_sources

import toytree
from toytree.infer.src.trees.mrp import _MRPScorer


def run():
    """Save objective gaps for the same 20 baseline datasets."""
    here = Path(__file__).resolve().parent
    refs = json.loads((here / "references.json").read_text())
    candidates = [toytree.tree(t) for t in refs["trees"]]
    rows = []
    for seed in range(20):
        sources = make_sources(6, seed)
        scorer = _MRPScorer(toytree.infer.get_mrp_matrix(sources))
        optimum = min(scorer.score(t) for t in candidates)
        for starts in [1, 10]:
            fit = toytree.infer.mrp_supertree(
                sources, nstarts=starts, seed=seed, full=True
            )
            rows.append(
                dict(
                    seed=seed,
                    nstarts=starts,
                    optimum=optimum,
                    score=fit["score"],
                    gap=fit["score"] - optimum,
                )
            )
    (here / "second_pass_exact.json").write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    run()
