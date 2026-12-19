"""Check diagnostic performance for broad polytomies after grouping updates."""

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from baseline import load

import toytree


def run():
    """Compare warmed signed-path diagnostics on star trees."""
    funcs = {
        "baseline": load()["diagnostics"],
        "optimized": toytree.infer.distance_tree_diagnostics,
    }
    rows = []
    for n in [200, 500]:
        tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(n)) + ");")
        data = tree.distance.get_tip_distance_matrix(df=True)
        for func in funcs.values():
            func(tree, data)
        for repeat in range(3):
            order = list(funcs) if repeat % 2 == 0 else list(reversed(funcs))
            for impl in order:
                start = time.perf_counter()
                result = funcs[impl](tree, data)
                rows.append(
                    dict(
                        n=n,
                        implementation=impl,
                        repeat=repeat,
                        seconds=time.perf_counter() - start,
                        rmse=result["rmse"],
                    )
                )
    Path(__file__).with_name("polytomy-recheck.json").write_text(
        json.dumps(rows, indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
