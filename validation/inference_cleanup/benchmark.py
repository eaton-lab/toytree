"""Warmed public-workflow differential results and timings for this cleanup."""

import json
import platform
import statistics
import sys
import time
import warnings
from pathlib import Path

import numpy as np

import toytree

output = Path(sys.argv[1])
t = toytree.rtree.unittree(30, treeheight=0.15, seed=4)
a = t.pcm.simulate_sequence_alignment(1000, seed=6, return_type="alignment")
s = toytree.rtree.unittree(8, treeheight=0.15, seed=4)
b = s.pcm.simulate_sequence_alignment(300, seed=6, return_type="alignment")
sources = [
    toytree.tree(x) for x in ["((a,b),(c,d));", "((a,b),(c,d));", "((a,c),(b,d));"]
]
functions = {
    "distance": lambda: toytree.infer.infer_distance_tree(a, full=True),
    "likelihood": lambda: toytree.infer.infer_likelihood_tree(
        b, model="K80", full=True
    ),
    "bootstrap": lambda: toytree.infer.infer_distance_tree(
        a, nreplicates=30, seed=5, support_method="fbp,tbe", full=True
    ),
    "mrp": lambda: toytree.infer.mrp_supertree(sources, seed=7, full=True),
    "consensus": lambda: toytree.infer.consensus_tree(sources),
}


def summarize(r):
    if isinstance(r, toytree.ToyTree):
        return {
            "tree": r.write(dist_formatter="%.17g"),
            "features": [
                {
                    f: float(getattr(n, f))
                    for f in ["support", "fbp", "tbe"]
                    if hasattr(n, f)
                }
                for n in r
            ],
        }
    if isinstance(r, dict):
        return {
            k: summarize(v)
            for k, v in r.items()
            if k
            in [
                "tree",
                "trees",
                "consensus",
                "distances",
                "diagnostics",
                "score",
                "log_likelihood",
                "fitted_model",
                "summary",
                "bootstrap",
                "n_failed",
                "support_denominator",
            ]
        }
    if hasattr(r, "to_numpy"):
        return r.to_numpy().tolist()
    if isinstance(r, list):
        return [summarize(v) for v in r]
    if isinstance(r, toytree.infer.NucleotideModel):
        return [r.name, r.base_frequencies.tolist(), r.exchangeabilities.tolist()]
    if isinstance(r, np.generic):
        return r.item()
    return r


out = {
    "versions": {"python": platform.python_version(), "numpy": np.__version__},
    "results": {},
    "seconds": {},
}
for name, f in functions.items():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f()
        times = []
        for _ in range(3):
            start = time.perf_counter()
            r = f()
            times.append(time.perf_counter() - start)
    out["results"][name] = summarize(r)
    out["seconds"][name] = {"runs": times, "median": statistics.median(times)}
    print(name, out["seconds"][name], flush=True)
output.write_text(json.dumps(out, indent=2, default=str))
