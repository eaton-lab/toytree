"""Reproducible fitting benchmarks on noisy distances with a known topology."""

import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

import toytree


def run():
    """Benchmark sparse fitting; timings exclude distance simulation."""
    rows = []
    for ntips in [30, 60, 100, 200]:
        tree = toytree.rtree.unittree(ntips, seed=17)
        data = tree.distance.get_tip_distance_matrix(df=True)
        rng = np.random.default_rng(52)
        noise = rng.normal(0, 0.1, data.shape)
        values = np.maximum(0, data.to_numpy() + (noise + noise.T) / 2)
        np.fill_diagonal(values, 0)
        data.iloc[:, :] = values
        for constrained in [False, True]:
            begin = perf_counter()
            result = toytree.infer.fit_distance_tree(
                tree, data, nonnegative=constrained, full=True
            )
            rows.append(
                dict(
                    ntips=ntips,
                    nonnegative=constrained,
                    seconds=perf_counter() - begin,
                    rmse=result["diagnostics"]["rmse"],
                    **result["solver"],
                )
            )
            print(rows[-1], flush=True)
    result = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        seed=52,
        benchmarks=rows,
    )
    Path(__file__).with_name("results.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
