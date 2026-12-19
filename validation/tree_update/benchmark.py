"""Reproducible old/new refresh, rooting and pruning measurements."""

import json
import resource
import statistics
import subprocess
import sys
import time
from contextlib import nullcontext
from pathlib import Path

from reference import baseline

import toytree
from toytree.mod._src.mod_topo import prune


def worker(mode, shape, size, operation):
    """Measure one workload, with construction excluded from timing."""
    size = int(size)
    kwargs = {"seed": 41} if shape == "unittree" else {}
    if shape == "star":
        root = toytree.Node()
        root._children = tuple(toytree.Node(f"t{i}", dist=1) for i in range(size))
        for child in root._children:
            child._up = root
        tree = toytree.ToyTree(root)
    else:
        tree = getattr(toytree.rtree, shape)(size, **kwargs)
    if operation == "prune_half":
        query = tree.get_tip_labels()[::2]
    else:
        query = [tree[i] for i in range(0, size, max(1, size // 10))]
    with baseline() if mode == "before" else nullcontext() as refs:
        prune_fn = refs["prune"] if refs else prune
        fn = {
            "update": tree._update,
            "root": lambda: tree.root(tree[0].name),
            "prune_half": lambda: prune_fn(tree, *query),
            "prune_sparse": lambda: prune_fn(tree, *query),
        }[operation]
        fn()
        samples = []
        for _ in range(3):
            start = time.perf_counter()
            result = fn()
            samples.append(time.perf_counter() - start)
            del result
        return dict(
            mode=mode,
            shape=shape,
            size=size,
            operation=operation,
            seconds=statistics.median(samples),
            samples=samples,
            peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(worker(*sys.argv[1:])))
    else:
        rows = []
        target = Path(__file__).with_name("results.json")
        for size in (100, 1000, 10000):
            for shape in ("baltree", "unittree", "imbtree"):
                for operation in ("update", "root", "prune_half", "prune_sparse"):
                    for mode in ("before", "after"):
                        args = [mode, shape, str(size), operation]
                        try:
                            output = subprocess.check_output(
                                [sys.executable, __file__, *args],
                                text=True,
                                timeout=300,
                            )
                            row = json.loads(output)
                        except subprocess.TimeoutExpired:
                            row = dict(
                                zip(("mode", "shape", "size", "operation"), args),
                                error="300-second workload timeout",
                            )
                        rows.append(row)
                        target.write_text(json.dumps(rows, indent=2) + "\n")
                        print(args, row.get("seconds", row.get("error")), flush=True)
