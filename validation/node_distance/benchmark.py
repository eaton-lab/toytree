"""Reproducible matrix timing/allocation comparison; run from repository root."""

import argparse
import gc
import json
import time
import tracemalloc
from pathlib import Path

import toytree


def main():
    """Measure all matrix blocks on four representative tree shapes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--tips", type=int, default=256)
    args = parser.parse_args()
    n = args.tips
    trees = {
        "balanced": toytree.rtree.baltree(n, seed=123),
        "ladder": toytree.rtree.imbtree(n, seed=123),
        "star": toytree.tree("(" + ",".join(f"t{i}:1" for i in range(n)) + ");"),
        "unary": toytree.tree("(" * n + "(a:1,b:1)" + ":1)" * n + ";"),
    }
    records = []
    for shape, tree in trees.items():
        for block in ["node", "tip", "internal_node"]:
            method = getattr(tree.distance, f"get_{block}_distance_matrix")
            method()
            times = []
            for _ in range(5):
                start = time.perf_counter()
                method()
                times.append(time.perf_counter() - start)
            gc.collect()
            tracemalloc.start()
            result = method()
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            records.append(
                dict(
                    shape=shape,
                    block=block,
                    nnodes=tree.nnodes,
                    size=result.shape[0],
                    seconds=min(times),
                    peak_bytes=peak,
                )
            )
    args.output.write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
