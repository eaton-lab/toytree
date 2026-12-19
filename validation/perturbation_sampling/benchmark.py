"""Fresh-process, single-threaded comparison with the unchanged enumerator."""

import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_perturbation import _sample_nni_neighbor

BASE = Path(__file__).resolve().parent


def worker(n, method):
    """Warm up, time three selections, and record peak process memory."""
    tree = toytree.rtree.random_topology(n, seed=71).unroot()
    rng = np.random.default_rng(57)

    def sample():
        if method == "old":
            neighbors = list(toytree.mod.iter_nni_n(tree, n=1, order="sorted"))
            return neighbors[int(rng.integers(len(neighbors)))]
        return _sample_nni_neighbor(tree, rng)

    sample()  # warm-up
    times, trees = [], []
    for _ in range(3):
        begin = time.perf_counter()
        result = sample()
        times.append(time.perf_counter() - begin)
        trees.append(result.write())
    return dict(
        n=n,
        method=method,
        seconds=times,
        median=float(np.median(times)),
        maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        trees=trees,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(worker(int(sys.argv[1]), sys.argv[2])))
    else:
        rows = []
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        for n in (30, 100, 300):
            for method in ("old", "new"):
                try:
                    done = subprocess.run(
                        [sys.executable, __file__, str(n), method],
                        env=env,
                        capture_output=True,
                        text=True,
                        timeout=180,
                        check=True,
                    )
                    row = json.loads(done.stdout)
                except Exception as error:
                    row = dict(n=n, method=method, error=str(error))
                rows.append(row)
                (BASE / "benchmark.json").write_text(json.dumps(rows, indent=2))
                print(n, method, row.get("median", row.get("error")), flush=True)
            if "trees" in rows[-1] and "trees" in rows[-2]:
                assert rows[-1]["trees"] == rows[-2]["trees"]
