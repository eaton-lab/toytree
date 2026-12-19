"""Fresh-process category scaling, with warm-up and three measured runs."""

import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer import NucleotideModel, SiteRateMixture
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning


def run(n, k):
    """Measure likelihood and branch-score evaluation on a common alignment."""
    tree = toytree.rtree.baltree(n, treeheight=0.3, seed=42)
    model = NucleotideModel("JC69")
    alignment = tree.pcm.simulate_sequence_alignment(
        nsites=1000, seed=42, return_type="alignment"
    )
    mixture = SiteRateMixture(np.geomspace(0.1, 3, k))
    ctx = _SequencePruning(tree, alignment, model, "likelihood", mixture)
    lengths = np.array([n.dist for n in tree])
    ctx.evaluate(lengths, True)
    result = dict(
        taxa=n,
        categories=k,
        sites=1000,
        patterns=len(ctx.counts),
        python=sys.version,
        numpy=np.__version__,
        threads=os.environ.get("OPENBLAS_NUM_THREADS"),
    )
    for gradient in [False, True]:
        start = time.perf_counter()
        for _ in range(10):
            site, score = ctx.evaluate(lengths, gradient)
        result["gradient_seconds" if gradient else "likelihood_seconds"] = (
            time.perf_counter() - start
        ) / 10
    result.update(
        log_likelihood=float(ctx.counts @ site),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(run(*map(int, sys.argv[1:]))))
    else:
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        with Path(__file__).with_name("benchmark.jsonl").open("w") as out:
            for n in [30, 100]:
                for k in [1, 2, 4]:
                    for repetition in range(4):
                        try:
                            proc = subprocess.run(
                                [sys.executable, __file__, str(n), str(k)],
                                capture_output=True,
                                text=True,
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
                            row = dict(taxa=n, categories=k, failure=str(exc))
                        row["repetition"] = repetition
                        out.write(json.dumps(row) + "\n")
                        out.flush()
                        print(
                            n,
                            k,
                            repetition,
                            row.get("gradient_seconds", row.get("failure")),
                            flush=True,
                        )
