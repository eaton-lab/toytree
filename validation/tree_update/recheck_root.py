"""Investigate the small-comb rooting timing regression with alternating batches."""

import json
import statistics
import time
from contextlib import nullcontext
from pathlib import Path

from reference import baseline

import toytree

tree = toytree.rtree.imbtree(100)
query = tree[0].name
samples = {"before": [], "after": []}
for rep in range(12):
    for mode in ("before", "after") if rep % 2 else ("after", "before"):
        with baseline() if mode == "before" else nullcontext():
            tree.root(query)
            start = time.perf_counter()
            for _ in range(20):
                tree.root(query)
            samples[mode].append((time.perf_counter() - start) / 20)
result = {
    "shape": "imbtree",
    "size": 100,
    "samples": samples,
    "medians": {k: statistics.median(v) for k, v in samples.items()},
}
Path(__file__).with_name("root-recheck.json").write_text(
    json.dumps(result, indent=2) + "\n"
)
