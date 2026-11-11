"""Run with a result path; compare runs before and after copier changes."""

import json
import platform
import statistics
import sys
import time

import toytree

# Removing the new hooks restores the original generic Python deepcopy baseline.
if "--legacy" in sys.argv:
    del toytree.Node.__deepcopy__
    del toytree.ToyTree.__deepcopy__

rows = []
for shape in ("baltree", "unittree", "imbtree"):
    for size in (30, 100, 500, 1000, 10000):
        kwargs = {"seed": 41} if shape == "unittree" else {}
        tree = getattr(toytree.rtree, shape)(size, **kwargs)
        for featured in (False, True):
            if featured:
                import numpy as np

                shared = {"array": np.arange(20), "items": [1, 2]}
                for node in tree:
                    node.extra = shared
            times = []
            try:
                tree.copy()
                for _ in range(5):
                    start = time.perf_counter()
                    result = tree.copy()
                    times.append(time.perf_counter() - start)
                row = {"seconds": statistics.median(times), "samples": times}
            except RecursionError:
                row = {"error": "RecursionError"}
            rows.append(dict(shape=shape, size=size, featured=featured, **row))
json.dump(
    {
        "python": platform.python_version(),
        "recursion_limit": sys.getrecursionlimit(),
        "results": rows,
    },
    open(sys.argv[1], "w"),
    indent=2,
)
