"""Fresh-process, single-thread search and cached/full proposal measurements."""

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
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

base = Path(__file__).parent
if len(sys.argv) > 1:
    n = int(sys.argv[1])
    truth = toytree.rtree.baltree(n, treeheight=0.4, seed=42).unroot()
    alignment = truth.pcm.simulate_sequence_alignment(
        1000, seed=42, return_type="alignment"
    )
    cache = EdgeLikelihoodCache(truth, alignment)
    local = next(cache.neighborhoods())
    start = cache.materialize(local, local.start)
    row = dict(
        taxa=n,
        sites=1000,
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads={
            key: os.getenv(key)
            for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
    )
    # Warm both likelihood paths, then measure identical fixed-length proposals.
    local.evaluate(local.start, False)
    candidate = cache.materialize(local, local.start)
    toytree.infer.sequence_tree_loglikelihood(candidate, alignment)
    t = time.perf_counter()
    for _ in range(50):
        local.evaluate(local.start, False)
    row["cached_50_seconds"] = time.perf_counter() - t
    t = time.perf_counter()
    for _ in range(50):
        toytree.infer.sequence_tree_loglikelihood(candidate, alignment)
    row["full_50_seconds"] = time.perf_counter() - t
    t = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        try:
            result = toytree.infer.search_sequence_tree(
                start, alignment, full=True, max_rounds=5
            )
            row.update(
                {
                    key: result[key]
                    for key in (
                        "stop_reason",
                        "proposals",
                        "accepted_moves",
                        "log_likelihood",
                        "initial_log_likelihood",
                        "local_likelihood_evaluations",
                    )
                }
            )
            row["topology_recovered"] = (
                result["tree"].get_topology_id() == truth.get_topology_id()
            )
        except Exception as exc:
            row["error"] = str(exc)
    row.update(
        search_seconds=time.perf_counter() - t,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        warnings=[str(w.message) for w in caught],
    )
    print(json.dumps(row))
else:
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    with (base / "benchmark.jsonl").open("w") as stream:
        for n in (4, 10, 30):
            for rep in range(4):
                try:
                    run = subprocess.run(
                        [sys.executable, __file__, str(n)],
                        capture_output=True,
                        text=True,
                        timeout=300,
                        env=env,
                        check=True,
                    )
                    row = json.loads(run.stdout)
                except subprocess.TimeoutExpired:
                    row = dict(taxa=n, timeout_seconds=300)
                row.update(repetition=rep, warmup=rep == 0)
                stream.write(json.dumps(row) + "\n")
                stream.flush()
                print(
                    n,
                    rep,
                    row.get("search_seconds"),
                    row.get("stop_reason"),
                    row.get("error"),
                    flush=True,
                )
