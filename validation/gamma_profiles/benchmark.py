"""Measure complete profiles in fresh single-threaded processes."""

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
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.5)
    data = tree.pcm.simulate_sequence_alignment(
        1000, rate_mixture=mix, seed=42, return_type="alignment"
    )
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        table = toytree.infer.profile_sequence_tree_alpha(
            tree, data, [0.2, 0.5, 1, 2, 10]
        )
    print(
        json.dumps(
            dict(
                taxa=n,
                sites=1000,
                grid=[0.2, 0.5, 1, 2, 10],
                seconds=time.perf_counter() - start,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                log_likelihoods=table.log_likelihood.tolist(),
                warnings=[str(w.message) for w in caught],
                python=sys.version,
                numpy=np.__version__,
                scipy=scipy.__version__,
                threads={
                    k: os.getenv(k)
                    for k in [
                        "OPENBLAS_NUM_THREADS",
                        "OMP_NUM_THREADS",
                        "MKL_NUM_THREADS",
                    ]
                },
            )
        )
    )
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
