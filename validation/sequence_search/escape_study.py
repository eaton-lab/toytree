"""Reproduce difficult endpoints and compare bounded escape strategies.

Run single-threaded with the repository environment. This is a diagnostic study,
not a repeated performance benchmark. No fitted model parameters are changed.
"""

import argparse
import json
import os
import platform
import signal
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree

BASE = Path(__file__).parent
parser = argparse.ArgumentParser()
parser.add_argument(
    "--case",
    choices=["12-tip-local-optimum", "6-tip-local-optimum", "30-tip-random-start"],
)
args = parser.parse_args()
metadata = dict(
    python=platform.python_version(),
    numpy=np.__version__,
    scipy=scipy.__version__,
    threads={
        key: os.environ.get(key)
        for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
    },
    max_rounds=40,
    max_evaluations=2000,
    max_refits=200,
    n_perturbations=8,
    perturbation_steps=3,
    seed=17,
    timeout_seconds=300,
    repetitions=1,
)
(BASE / "escape_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def timeout(signum, frame):
    """Report an unfinished case rather than implying completion."""
    raise TimeoutError("Strategy exceeded 300 seconds.")


signal.signal(signal.SIGALRM, timeout)
saved = json.loads((BASE / "terminal_audit.json").read_text())
cases = [
    (
        "12-tip-local-optimum",
        toytree.tree(saved["audits"][0]["tree"]),
        toytree.Alignment(saved["alignment"]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.5),
    )
]
small = [
    json.loads(line) for line in (BASE / "reliability.jsonl").read_text().splitlines()
]
for case in small:
    if (
        case["taxa"] == 6
        and case["shape"] == "unbalanced"
        and case["scenario"] == "short_gamma"
        and case["seed"] == 29
    ):
        # Reproduce the previously recorded inferior completed random endpoint.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prior = toytree.infer.search_sequence_tree_multistart(
                [],
                toytree.Alignment(case["alignment"]),
                n_random=2,
                seed=29,
                rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(0.5),
                full=True,
            )
        cases.append(
            (
                "6-tip-local-optimum",
                prior["results"][1]["tree"],
                toytree.Alignment(case["alignment"]),
                toytree.infer.SiteRateMixture.discrete_gamma(0.5),
            )
        )
# Larger independent example; these modest runs do not establish scalability.
truth = toytree.rtree.baltree(30, treeheight=0.4).unroot()
alignment = truth.pcm.simulate_sequence_alignment(500, seed=51, return_type="alignment")
start = toytree.rtree.random_topology(
    30, names=sorted(alignment.names), seed=51
).unroot()
for node in start[:-1]:
    node._dist = 0.05
start._update()
cases.append(("30-tip-random-start", start, alignment, None))
rows = []
if args.case:
    rows = [
        r
        for r in json.loads((BASE / "escape_study.json").read_text())
        if r["case"] != args.case
    ]
for name, tree, alignment, mixture in cases:
    if args.case and name != args.case:
        continue
    for strategy in ("screen", "audit", "perturb"):
        begin = time.perf_counter()
        row = dict(case=name, strategy=strategy)
        signal.alarm(300)
        with warnings.catch_warnings(record=True) as caught:
            try:
                if strategy == "perturb":
                    result = toytree.infer.search_sequence_tree_perturb(
                        tree,
                        alignment,
                        n_perturbations=8,
                        perturbation_steps=3,
                        seed=17,
                        max_rounds=40,
                        max_evaluations=2000,
                        max_refits=200,
                        rate_mixture=mixture,
                        full=True,
                    )
                    row["attempts"] = (
                        result["attempts"].reset_index().to_dict("records")
                    )
                    row["complete"] = result["complete"]
                else:
                    result = toytree.infer.search_sequence_tree(
                        tree,
                        alignment,
                        verify_neighbors=strategy == "audit",
                        max_rounds=40,
                        max_evaluations=2000,
                        max_refits=200,
                        rate_mixture=mixture,
                        full=True,
                    )
                    row["complete"] = result["search_complete"]
                row.update(
                    {
                        k: result[k]
                        for k in (
                            "log_likelihood",
                            "stop_reason",
                            "proposals",
                            "full_refits",
                        )
                    }
                )
                row["tree"] = result["tree"].write()
                exact = toytree.infer.sequence_tree_loglikelihood(
                    result["tree"], alignment, rate_mixture=mixture
                )
                assert abs(exact - result["log_likelihood"]) < 1e-6
            except Exception as exc:
                row["error"] = str(exc)
            finally:
                signal.alarm(0)
        row["warnings"] = [str(w.message) for w in caught]
        row["seconds"] = time.perf_counter() - begin
        rows.append(row)
        (BASE / "escape_study.json").write_text(
            json.dumps(rows, indent=2, default=str) + "\n"
        )
        print(name, strategy, row.get("log_likelihood"), row["seconds"], flush=True)
