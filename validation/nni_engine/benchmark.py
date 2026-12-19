"""Single-threaded, warm median comparisons with frozen prechange algorithms."""

import json
import os
import platform
import statistics
import sys
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.inference_cleanup.import_snapshot import load_snapshot
reference_moves = load_snapshot('validation.nni_engine.reference_moves')
reference_nni = load_snapshot('validation.nni_engine.reference_nni')


def measure(call):
    """Warm once and retain three elapsed durations."""
    call()
    elapsed = []
    for _ in range(3):
        start = time.perf_counter()
        call()
        elapsed.append(time.perf_counter() - start)
    return {"seconds": elapsed, "median": statistics.median(elapsed)}


def main():
    """Save timings only after numerical and ordered-topology checks pass."""
    results = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "threads": {
            k: os.environ.get(k)
            for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
        "walk": [],
        "local": [],
    }
    selected = next(
        (int(a.split("=")[1]) for a in sys.argv if a.startswith("--walk-size=")), None
    )
    sizes = (
        ()
        if "--local-only" in sys.argv
        else ((selected,) if selected else (30, 100, 300, 500))
    )
    for size in sizes:
        tree = toytree.rtree.unittree(size, seed=12).unroot()

        def old():
            return reference_moves.move_nni_n(tree, n=5, mode="walk", seed=4)

        def new():
            return tree.mod.move_nni_n(n=5, mode="walk", seed=4)

        assert old().write() == new().write()
        row = {"taxa": size, "steps": 5, "before": measure(old), "after": measure(new)}
        results["walk"].append(row)
        print(json.dumps(row), flush=True)
    rng = np.random.default_rng(4)
    for size, sites in () if selected else ((30, 1000), (100, 2000)):
        tree = toytree.rtree.unittree(size, seed=12).unroot()
        alignment = toytree.Alignment(
            rng.choice(list("ACGT"), (size, sites)), names=tree.get_tip_labels()
        )
        model = toytree.infer.NucleotideModel("JC69")
        row = {"taxa": size, "sites": sites}
        reference = None
        for backend in ("before", "numpy", "numba"):
            cache = (
                reference_nni.EdgeLikelihoodCache(tree, alignment, model, "likelihood")
                if backend == "before"
                else EdgeLikelihoodCache(
                    tree, alignment, model, "likelihood", backend=backend
                )
            )
            local = next(cache.neighborhoods())
            score, gradient = local.evaluate(local.start)
            if reference is None:
                reference = (score, gradient)
            np.testing.assert_allclose(score, reference[0], atol=1e-8, rtol=0)
            np.testing.assert_allclose(gradient, reference[1], atol=1e-6, rtol=1e-6)
            row[backend] = measure(
                lambda: [local.evaluate(local.start) for _ in range(100)]
            )
        results["local"].append(row)
        print(json.dumps(row), flush=True)
    filename = (
        f"walk-{selected}.json"
        if selected
        else ("local_results.json" if "--local-only" in sys.argv else "results.json")
    )
    Path(__file__).with_name(filename).write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
