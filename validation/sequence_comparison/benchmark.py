"""Measure complete 12-candidate comparisons in fresh single-thread processes."""

import json
import os
import resource
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree

if len(sys.argv) > 1:
    n = int(sys.argv[1])
    tree = toytree.rtree.baltree(n, treeheight=0.4, seed=42)
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    data = tree.pcm.simulate_sequence_alignment(
        1000,
        model=model,
        rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(0.7),
        seed=42,
        return_type="alignment",
    )
    candidates = [
        n + s
        for n in ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]
        for s in ("", "+G")
    ]
    start = time.perf_counter()
    row = dict(taxa=n, sites=1000, candidates=candidates)
    with warnings.catch_warnings(record=True) as caught:
        try:
            table = toytree.infer.compare_sequence_models(
                tree, data, candidates, on_error="record"
            )
            row.update(
                best_model=table.attrs["best_model"],
                complete=table.attrs["complete"],
                comparison=json.loads(table.reset_index().to_json(orient="records")),
            )
        except Exception as exc:
            row["failure"] = str(exc)
    row.update(
        seconds=time.perf_counter() - start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        warnings=[str(w.message) for w in caught],
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads={
            k: os.getenv(k)
            for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]
        },
    )
    print(json.dumps(row))
else:
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    with Path(__file__).with_name("benchmark.jsonl").open("w") as out:
        for n in [4, 30]:
            for rep in range(4):
                try:
                    proc = subprocess.run(
                        [sys.executable, __file__, str(n)],
                        text=True,
                        capture_output=True,
                        check=True,
                        timeout=300,
                        env=env,
                    )
                    row = json.loads(proc.stdout)
                except (
                    subprocess.CalledProcessError,
                    subprocess.TimeoutExpired,
                ) as exc:
                    row = dict(taxa=n, failure=str(exc))
                row["repetition"] = rep
                out.write(json.dumps(row) + "\n")
                out.flush()
                print(n, rep, row.get("seconds", row.get("failure")), flush=True)
