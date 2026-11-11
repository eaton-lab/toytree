"""Seeded public-API differential and warmed timing probe (no optional backend)."""

import argparse
import inspect
import json
import resource
import time
import tracemalloc
from pathlib import Path

import numpy as np
import pandas as pd

import toytree


def probe():
    api = {
        name: str(inspect.signature(getattr(toytree.pcm, name)))
        for name in toytree.pcm.__all__
    }
    output, timings = {}, {}
    for n in (8, 64):
        tree = toytree.rtree.unittree(n, seed=31)
        labels = tree.get_tip_labels()
        rng = np.random.default_rng(49)
        y = pd.Series(rng.normal(size=n), index=labels)
        frame = pd.DataFrame({"y": y, "x": rng.normal(size=n)}, index=labels)
        states = pd.Series(np.arange(n) % 2, index=labels)
        cases = {
            "simulation": lambda: tree.pcm.simulate_continuous_trait(seed=57),
            "discrete_simulation": lambda: tree.pcm.simulate_discrete_trait(
                nstates=3, model="ARD", seed=57
            ),
            "continuous": lambda: tree.pcm.fit_continuous_ml(y, model="BM"),
            "ctmc": lambda: tree.pcm.fit_discrete_ctmc(states, 2, "ER"),
            "regression": lambda: tree.pcm.pgls("y ~ x", data=frame, lambda_=0.5),
            "threshold": lambda: tree.pcm.fit_discrete_threshold_mcmc(
                states, 2, nsteps=35, burnin=10, nchains=2, seed=53
            ),
        }
        for name, call in cases.items():
            result = call()
            durations = []
            for _ in range(5):
                start = time.perf_counter()
                result = call()
                durations.append(time.perf_counter() - start)
            tracemalloc.start()
            call()
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            key = f"{name}_{n}"
            timings[key] = {
                "median_seconds": float(np.median(durations)),
                "peak_python_bytes": peak,
            }
            if name.endswith("simulation"):
                values = result.to_numpy()
            elif name == "continuous":
                values = [result.log_likelihood, result.mu, result.sigma2]
            elif name == "ctmc":
                values = np.r_[result.log_likelihood, result.qmatrix.to_numpy().ravel()]
            elif name == "regression":
                values = np.r_[result.params, result.log_likelihood]
            else:
                values = result.group_liability_draws
            output[key] = np.asarray(values).tolist()
    return {
        "api": api,
        "values": output,
        "timings": timings,
        "peak_process_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(probe(), indent=2))
