"""Held-out matched-budget evaluation; no adaptation of the policy to results."""

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

from policy import adaptive_search

import toytree

BASE = Path(__file__).parent
batch_remaining = None
spec = importlib.util.spec_from_file_location(
    "recovery_study", BASE.parent / "search_recovery/study.py"
)
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)


def worker(c):
    """Return scores, work, and failures without concealing incomplete runs."""
    begin = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if c["strategy"] == "exhaustive":
            row = prior.exhaustive(c)
        else:
            truth, aln, mix, starts = prior.data(c["n"], c["scenario"], c["seed"])
            tree = starts[c["start"]]
            before = tree.write()
            p, f = {6: (120, 60), 12: (180, 80), 30: (180, 40)}[c["n"]]
            opts = dict(
                rate_mixture=mix,
                max_rounds=30,
                max_evaluations=p,
                max_refits=f,
                verify_neighbors=True,
            )
            if c["strategy"] == "single":
                result = toytree.infer.search_sequence_tree(
                    tree, aln, full=True, **opts
                )
                best = result
                chunks = []
            else:
                opts.update(
                    n_perturbations=2,
                    perturbation_steps=3,
                    seed=c["seed"] + 300,
                    max_evaluations_per_attempt=p // 3,
                    max_refits_per_attempt=f // 3,
                )
                if c["strategy"] == "adaptive":
                    result = adaptive_search(tree, aln, **opts)
                else:
                    result = toytree.infer.search_sequence_tree_perturb(
                        tree, aln, full=True, **opts
                    )
                best = result["best_result"]
                chunks = result["attempts"].reset_index().to_dict("records")
            actual = prior.score(result["tree"], aln, mix)
            assert abs(actual - result["log_likelihood"]) < 1e-7
            assert result["proposals"] <= p and result["full_refits"] <= f
            assert tree.write() == before
            row = dict(
                score=actual,
                topology=result["tree"].get_topology_id(),
                tree=result["tree"].write(dist_formatter="%.17g"),
                rf=truth.distance.get_treedist_rf(result["tree"], normalize=True),
                proposals=result["proposals"],
                full_refits=result["full_refits"],
                proposal_limit=p,
                refit_limit=f,
                chunks=chunks,
                stop=result["stop_reason"],
                best_stop=best["stop_reason"],
                neighborhood_verified=best["neighborhood_verified"],
            )
    row.update(
        config=c,
        seconds=time.perf_counter() - begin,
        warnings=list(dict.fromkeys(str(w.message) for w in caught)),
    )
    return row


def run(c):
    """Save every bounded worker outcome, including failures and timeouts."""
    global batch_remaining
    path = BASE / (
        "-".join(str(c[k]) for k in ("n", "scenario", "seed", "start", "strategy"))
        + ".json"
    )
    if path.exists():
        return
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    try:
        done = subprocess.run(
            [sys.executable, __file__, "worker", json.dumps(c)],
            env=env,
            capture_output=True,
            text=True,
            check=True,
            timeout=300,
        )
        row = json.loads(done.stdout)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
        row = dict(config=c, error=str(exc), stderr=str(exc.stderr))
    path.write_text(json.dumps(row, indent=2) + "\n")
    print(path.stem, "failed" if "error" in row else "finished", flush=True)
    if batch_remaining is not None:
        batch_remaining -= 1
        if not batch_remaining:
            raise SystemExit(0)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    else:
        if len(sys.argv) > 2:
            batch_remaining = int(sys.argv[2])
            assert batch_remaining > 0
        lock = BASE / "frozen-policy.sha256"
        digest = hashlib.sha256((BASE / "policy.py").read_bytes()).hexdigest()
        if lock.exists():
            assert lock.read_text().strip() == digest, "Policy changed after freezing"
        else:
            lock.write_text(digest + "\n")
        for n in (6, 12, 30):
            for scenario in ("short_internal", "unequal_gamma"):
                for seed in (41, 53):
                    if n == 6:
                        run(
                            dict(
                                n=n,
                                scenario=scenario,
                                seed=seed,
                                start="reference",
                                strategy="exhaustive",
                            )
                        )
                    for start in ("bionj", "random"):
                        for strategy in ("single", "fixed", "adaptive"):
                            run(
                                dict(
                                    n=n,
                                    scenario=scenario,
                                    seed=seed,
                                    start=start,
                                    strategy=strategy,
                                )
                            )
