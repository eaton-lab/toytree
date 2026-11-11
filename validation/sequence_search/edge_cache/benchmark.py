"""Fresh-process, single-thread complete fit/search comparisons; 3 repetitions."""

# ruff: noqa: E402
import json
import os
import platform
import resource
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests/infer"))
sys.path.insert(0, str(ROOT / "validation/sequence_search/allocation"))
from study import data
from test_sequence_edge import FullEdgeLikelihood

from toytree.infer.src.likelihood import sequence_tree

BASE = Path(__file__).parent


def worker(n, kind, implementation):
    """Measure a full public call and retain numerical comparison data."""
    _, tree, aln = data(n, 17)
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)
        if kind == "gamma"
        else None
    )
    if implementation == "full":
        sequence_tree.FixedEdgeLikelihood = FullEdgeLikelihood
    # Warm the same full fitting code on a small independently simulated tree.
    small = toytree.rtree.baltree(6, treeheight=0.4)
    warm = small.pcm.simulate_sequence_alignment(100, seed=1, return_type="alignment")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        toytree.infer.fit_sequence_tree(small, warm, rate_mixture=mixture)
        start = time.perf_counter()
        if kind == "search":
            fit = toytree.infer.search_sequence_tree(
                tree,
                aln,
                max_evaluations=2 * (n - 3),
                max_refits=3,
                max_rounds=2,
                full=True,
            )
            result = fit["best_fit"]
        else:
            fit = result = toytree.infer.fit_sequence_tree(
                tree, aln, rate_mixture=mixture, full=True
            )
        elapsed = time.perf_counter() - start
    return dict(
        taxa=n,
        sites=aln.nsites,
        kind=kind,
        implementation=implementation,
        seconds=elapsed,
        peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        likelihood=fit["log_likelihood"],
        lengths=[x.dist for x in fit["tree"]],
        topology=fit["tree"].get_topology_id(),
        solver=result["solver"],
        stop_reason=fit.get("stop_reason"),
        proposals=fit.get("proposals"),
        full_refits=fit.get("full_refits"),
        warnings=[str(x.message) for x in caught],
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(worker(int(sys.argv[1]), sys.argv[2], sys.argv[3])))
    else:
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        (BASE / "metadata.json").write_text(
            json.dumps(
                dict(
                    python=platform.python_version(),
                    numpy=np.__version__,
                    scipy=scipy.__version__,
                    threads=1,
                    repetitions=3,
                    timeout_seconds=300,
                ),
                indent=2,
            )
        )
        for n in (30, 100):
            for kind in ("homogeneous", "gamma", "search"):
                for repeat in range(3):
                    for implementation in ("full", "cached"):
                        path = BASE / f"{n}-{kind}-{repeat}-{implementation}.json"
                        if path.exists():
                            continue
                        try:
                            run = subprocess.run(
                                [
                                    sys.executable,
                                    __file__,
                                    str(n),
                                    kind,
                                    implementation,
                                ],
                                env=env,
                                capture_output=True,
                                text=True,
                                timeout=300,
                                check=True,
                            )
                            row = json.loads(run.stdout)
                        except (
                            subprocess.TimeoutExpired,
                            subprocess.CalledProcessError,
                        ) as exc:
                            row = dict(error=str(exc))
                        path.write_text(json.dumps(row, indent=2))
                        print(
                            path.name, row.get("seconds", row.get("error")), flush=True
                        )
