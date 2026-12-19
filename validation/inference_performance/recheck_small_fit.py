"""Recheck the small fitting regression with matched, warmed alternating runs."""

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from baseline import load

import toytree


def run():
    """Separate startup variability from steady-state tree-only fitting cost."""
    funcs = {"baseline": load()["fit"], "optimized": toytree.infer.fit_distance_tree}
    tree = toytree.rtree.unittree(30, treeheight=0.1, seed=41)
    matrix = tree.distance.get_tip_distance_matrix(df=True)
    for func in funcs.values():
        func(tree, matrix)
    rows = []
    for repeat in range(10):
        order = list(funcs) if repeat % 2 == 0 else list(reversed(funcs))
        for impl in order:
            start = time.perf_counter()
            result = funcs[impl](tree, matrix)
            rows.append(
                dict(
                    implementation=impl,
                    repeat=repeat,
                    seconds=time.perf_counter() - start,
                    length_sum=sum(n.dist for n in result),
                )
            )
    Path(__file__).with_name("small-fit-recheck.json").write_text(
        json.dumps(rows, indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
