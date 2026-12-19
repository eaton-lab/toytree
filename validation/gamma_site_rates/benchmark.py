"""Warm-up plus three fresh-process full fits; five-minute repetition limit."""

import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy

import toytree
from toytree.infer import SiteRateMixture, fit_sequence_tree

if len(sys.argv) > 1:
    n = int(sys.argv[1])
    mode = sys.argv[2]
    tree = toytree.rtree.baltree(n, treeheight=0.4, seed=42)
    mixture = SiteRateMixture.discrete_gamma(0.5)
    data = tree.pcm.simulate_sequence_alignment(
        1000, rate_mixture=mixture, seed=42, return_type="alignment"
    )
    start = time.perf_counter()
    fit = fit_sequence_tree(
        tree,
        data,
        rate_mixture=None
        if mode == "homogeneous"
        else (mixture if mode == "fixed" else SiteRateMixture.discrete_gamma(1)),
        fit_alpha=mode == "estimated",
        full=True,
    )
    print(
        json.dumps(
            dict(
                taxa=n,
                sites=1000,
                mode=mode,
                seconds=time.perf_counter() - start,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                alpha=fit["rate_mixture"].alpha,
                log_likelihood=fit["log_likelihood"],
                solver=fit["solver"],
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
            for mode in ["homogeneous", "fixed", "estimated"]:
                for rep in range(4):
                    try:
                        proc = subprocess.run(
                            [sys.executable, __file__, str(n), mode],
                            text=True,
                            capture_output=True,
                            check=True,
                            timeout=300,
                            env=env,
                        )
                        row = json.loads(proc.stdout)
                        row["warnings"] = proc.stderr
                    except (
                        subprocess.CalledProcessError,
                        subprocess.TimeoutExpired,
                    ) as exc:
                        row = dict(taxa=n, mode=mode, failure=str(exc))
                    row["repetition"] = rep
                    out.write(json.dumps(row) + "\n")
                    out.flush()
                    print(
                        n, mode, rep, row.get("seconds", row.get("failure")), flush=True
                    )
