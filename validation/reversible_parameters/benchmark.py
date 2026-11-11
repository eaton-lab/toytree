"""Complete reversible fits; fresh processes, warm-up plus three repetitions."""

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
    n, mode = int(sys.argv[1]), sys.argv[2]
    tree = toytree.rtree.baltree(n, treeheight=0.4, seed=42)
    truth = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=[0.32, 0.18, 0.22, 0.28],
        exchangeabilities=[1, 4, 1.5, 0.5, 2, 0.8],
    )
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    data = tree.pcm.simulate_sequence_alignment(
        1000,
        model=truth,
        rate_mixture=mix,
        seed=42,
        return_type="alignment",
    )
    name = mode.split("_")[0]
    selected = ("base_frequencies",)
    kwargs = dict(base_frequencies=[0.25] * 4)
    if name == "TN93":
        kwargs["kappa"] = (2, 2)
        selected = ("kappa", "base_frequencies")
    if name == "GTR":
        kwargs["exchangeabilities"] = [1] * 6
        selected = ("exchangeabilities", "base_frequencies")
    model = toytree.infer.NucleotideModel(name, **kwargs)
    start = time.perf_counter()
    row = dict(taxa=n, sites=1000, mode=mode)
    with warnings.catch_warnings(record=True) as caught:
        try:
            fit = toytree.infer.fit_sequence_tree(
                tree,
                data,
                model=model,
                fit_parameters=selected,
                rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(1)
                if mode.endswith("gamma")
                else None,
                fit_alpha=mode.endswith("gamma"),
                full=True,
            )
            row.update(log_likelihood=fit["log_likelihood"], solver=fit["solver"])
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
        for n in [6, 30]:
            for mode in ["F81", "TN93", "GTR", "GTR_gamma"]:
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
                    except (
                        subprocess.CalledProcessError,
                        subprocess.TimeoutExpired,
                    ) as exc:
                        row = dict(taxa=n, sites=1000, mode=mode, failure=str(exc))
                    row["repetition"] = rep
                    out.write(json.dumps(row) + "\n")
                    out.flush()
                    print(
                        n, mode, rep, row.get("seconds", row.get("failure")), flush=True
                    )
