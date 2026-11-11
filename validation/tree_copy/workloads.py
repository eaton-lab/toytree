"""Fresh-process memory and copy-returning workload comparisons."""

import copy
import json
import resource
import statistics
import subprocess
import sys
import time
from pathlib import Path

import toytree


def legacy():
    """Restore former copy implementation for an isolated baseline process."""
    del toytree.Node.__deepcopy__
    del toytree.ToyTree.__deepcopy__

    def node_copy(self, detach=False):
        if detach:
            parent = self._up
            self._up = None
            result = copy.deepcopy(self)
            self._up = parent
            return result
        root = copy.deepcopy(self.get_treenode())
        return next(
            n for n in root.traverse() if n.idx == self.idx and n.name == self.name
        )

    toytree.Node.copy = node_copy


def worker(mode, operation):
    """Measure one workload in a fresh process."""
    if mode == "before":
        legacy()
    size = 10000 if operation == "memory" else 100
    tree = toytree.rtree.unittree(size, seed=41)
    mtree = toytree.mtree([tree] * 5) if operation == "multitree" else None
    matrix = (
        tree.distance.get_tip_distance_matrix(df=True) if operation == "fit" else None
    )
    operations = {
        "memory": tree.copy,
        "copy": tree.copy,
        "node": tree[0].copy,
        "detach": lambda: tree[-2].copy(detach=True),
        "multitree": lambda: mtree.copy(),
        "relabel": lambda: tree.relabel(fn=lambda name: "x" + name),
        "data": lambda: tree.set_node_data("extra", default=1),
        "prune": lambda: tree.mod.prune(*tree.get_tip_labels()[:50]),
        "root": lambda: tree.root(tree[0].name),
        "fit": lambda: toytree.infer.fit_distance_tree(tree, matrix),
    }
    func = operations[operation]
    func()
    samples = []
    for _ in range(5):
        start = time.perf_counter()
        result = func()
        samples.append(time.perf_counter() - start)
        del result
    print(
        json.dumps(
            dict(
                mode=mode,
                operation=operation,
                seconds=statistics.median(samples),
                samples=samples,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            )
        )
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        worker(*sys.argv[1:])
    else:
        rows = []
        for operation in (
            "memory",
            "copy",
            "node",
            "detach",
            "multitree",
            "relabel",
            "data",
            "prune",
            "root",
            "fit",
        ):
            for mode in ("before", "after"):
                for _ in range(3):
                    output = subprocess.check_output(
                        [sys.executable, __file__, mode, operation],
                        text=True,
                        timeout=300,
                    )
                    rows.append(json.loads(output))
        Path(__file__).with_name("workloads.json").write_text(
            json.dumps(rows, indent=2) + "\n"
        )
