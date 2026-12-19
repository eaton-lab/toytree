"""Equal-budget search allocation experiments and full-refit profiles.

Run `python study.py run` single-threaded. Each worker has a 180-second wall
limit; records include unsuccessful/unfinished cases. Two seeds at each size
are paired across strategies, not independent timing repetitions.
"""

import argparse
import cProfile
import json
import os
import platform
import pstats
import resource
import signal
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree

BASE = Path(__file__).parent
THREADS = {
    k: "1" for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
}


def data(ntips, seed):
    """Generate matched observations and a distant independent starting tree."""
    maker = toytree.rtree.baltree if seed == 17 else toytree.rtree.imbtree
    truth = maker(ntips, treeheight=0.4).unroot()
    alignment = truth.pcm.simulate_sequence_alignment(
        200, seed=seed, return_type="alignment"
    )
    tree = toytree.rtree.random_topology(
        ntips, names=sorted(alignment.names), seed=seed + 100
    ).unroot()
    for node in tree[:-1]:
        node._dist = 0.05
    tree._update()
    return truth, tree, alignment


def worker(ntips, seed, strategy):
    """Run one strategy in a fresh process with explicit shared controls."""
    truth, tree, alignment = data(ntips, seed)
    # Warm up the common likelihood path, outside the measured workload.
    toytree.infer.sequence_tree_loglikelihood(tree, alignment)
    per_proposals = 4 * (ntips - 3)  # two complete local scans
    per_refits = 3  # initial fit plus two accepted candidates
    row = dict(
        taxa=ntips,
        seed=seed,
        shape="balanced" if seed == 17 else "ladder",
        sites=alignment.nsites,
        strategy=strategy,
        proposal_budget=3 * per_proposals,
        refit_budget=3 * per_refits,
        proposals_per_attempt=per_proposals,
        refits_per_attempt=per_refits,
        max_rounds=20,
        max_iter=500,
        verify_neighbors=False,
    )
    begin = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if strategy == "random":
                rng = np.random.default_rng(seed)
                starts = [tree]
                for _ in range(2):
                    candidate = toytree.rtree.random_topology(
                        ntips, names=sorted(alignment.names), seed=rng
                    ).unroot()
                    for node in candidate[:-1]:
                        node._dist = 0.1
                    candidate._update()
                    starts.append(candidate)
                runs, attempts = [], []
                for candidate in starts:
                    try:
                        run = toytree.infer.search_sequence_tree(
                            candidate,
                            alignment,
                            max_rounds=20,
                            max_evaluations=per_proposals,
                            max_refits=per_refits,
                            verify_neighbors=False,
                            full=True,
                        )
                        attempts.append(
                            {
                                k: run[k]
                                for k in (
                                    "log_likelihood",
                                    "search_complete",
                                    "proposals",
                                    "full_refits",
                                    "stop_reason",
                                    "errors",
                                )
                            }
                        )
                    except toytree.utils.ToytreeError as exc:
                        run = None
                        attempts.append(
                            dict(
                                error=str(exc),
                                full_refits=1,
                                proposals=0,
                                search_complete=False,
                            )
                        )
                    runs.append(run)
                available = [r for r in runs if r is not None]
                if not available:
                    raise RuntimeError("All initial fits failed.")
                result = max(available, key=lambda r: r["log_likelihood"])
                row["attempts"] = attempts
                row["full_refits"] = sum(r["full_refits"] for r in attempts)
                row["proposals"] = sum(r["proposals"] for r in attempts)
                row["complete"] = all(r["search_complete"] for r in attempts)
                if runs[0] is None:
                    raise RuntimeError(
                        "Common initial fit failed: " + attempts[0]["error"]
                    )
                row["initial_score"] = runs[0]["initial_log_likelihood"]
            else:
                caps = (
                    {}
                    if strategy == "uncapped"
                    else dict(
                        max_evaluations_per_attempt=per_proposals,
                        max_refits_per_attempt=per_refits,
                    )
                )
                result = toytree.infer.search_sequence_tree_perturb(
                    tree,
                    alignment,
                    n_perturbations=2,
                    perturbation_steps=4 if strategy == "long" else 1,
                    seed=seed,
                    verify_neighbors=False,
                    max_rounds=20,
                    max_evaluations=row["proposal_budget"],
                    max_refits=row["refit_budget"],
                    full=True,
                    **caps,
                )
                row["attempts"] = result["attempts"].reset_index().to_dict("records")
                row.update(
                    {
                        k: result[k]
                        for k in ("full_refits", "proposals", "complete", "stop_reason")
                    }
                )
                row["initial_score"] = result["results"][0]["initial_log_likelihood"]
            row["score"] = result["log_likelihood"]
            row["gain"] = row["score"] - row["initial_score"]
            row["tree"] = result["tree"].write()
            row["rf"] = result["tree"].distance.get_treedist_rf(truth, normalize=True)
            row["attempts_run"] = len(row["attempts"])
            row["gain_per_proposal"] = row["gain"] / max(1, row["proposals"])
            row["gain_per_full_refit"] = row["gain"] / row["full_refits"]
            exact = toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment)
            assert abs(exact - row["score"]) < 1e-6
            assert row["proposals"] <= row["proposal_budget"]
            assert row["full_refits"] <= row["refit_budget"]
        except Exception as exc:
            row["error"] = f"{type(exc).__name__}: {exc}"
    row["warnings"] = [str(w.message) for w in caught]
    row["seconds"] = time.perf_counter() - begin
    row["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if "gain" in row:
        row["gain_per_second"] = row["gain"] / row["seconds"]
    return row


def profile(ntips, mixture_name):
    """Separate preparation, optimization and independent fit verification costs."""
    _, tree, alignment = data(ntips, 17)
    mixture = (
        None
        if mixture_name == "homogeneous"
        else toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    )
    toytree.infer.sequence_tree_loglikelihood(tree, alignment, rate_mixture=mixture)
    profiler = cProfile.Profile()
    row = dict(taxa=ntips, sites=alignment.nsites, mixture=mixture_name)

    def profile_timeout(signum, frame):
        raise TimeoutError("Profile exceeded 170 seconds; partial timings retained.")

    signal.signal(signal.SIGALRM, profile_timeout)
    signal.alarm(170)
    begin = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            profiler.enable()
            fit = toytree.infer.fit_sequence_tree(
                tree, alignment, rate_mixture=mixture, full=True
            )
            profiler.disable()
            row["score"] = fit["log_likelihood"]
            row["solver"] = fit["solver"]
        except Exception as exc:
            profiler.disable()
            row["error"] = f"{type(exc).__name__}: {exc}"
        finally:
            signal.alarm(0)
    row["seconds"] = time.perf_counter() - begin
    row["warnings"] = [str(w.message) for w in caught]
    stats = pstats.Stats(profiler)
    ordered = sorted(stats.stats.items(), key=lambda item: -item[1][3])
    retained = [
        item
        for index, item in enumerate(ordered)
        if index < 60
        or Path(item[0][0]).name
        in {
            "sequence_tree.py",
            "_prepared_alignment.py",
            "_sequence_parameters.py",
            "_minimize.py",
        }
    ]
    row["functions"] = [
        dict(
            file=Path(key[0]).name,
            line=key[1],
            name=key[2],
            calls=value[1],
            self_seconds=value[2],
            cumulative_seconds=value[3],
        )
        for key, value in retained
    ]
    row["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return row


def run_all():
    """Run serial fresh-process experiments with reproducible metadata."""
    metadata = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads=THREADS,
        timeout_seconds=180,
        timing_repetitions=1,
        model="JC69",
        seeds=[17, 29],
        taxa=[30, 60, 100],
    )
    (BASE / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    jobs = [
        ("worker", n, seed, strategy)
        for n in (30, 60, 100)
        for seed in (17, 29)
        for strategy in ("uncapped", "short", "long", "random")
    ]
    jobs += [
        ("profile", n, 17, mixture)
        for n in (30, 100)
        for mixture in ("homogeneous", "gamma")
    ]
    for mode, n, seed, strategy in jobs:
        path = BASE / f"{mode}-{n}-{seed}-{strategy}.json"
        if path.exists():
            continue
        command = [
            sys.executable,
            __file__,
            mode,
            "--taxa",
            str(n),
            "--seed",
            str(seed),
            "--strategy",
            strategy,
        ]
        begin = time.perf_counter()
        try:
            proc = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=180,
                env={**os.environ, **THREADS},
            )
            if proc.returncode:
                row = dict(
                    error=proc.stderr,
                    returncode=proc.returncode,
                    taxa=n,
                    seed=seed,
                    strategy=strategy,
                )
            else:
                row = json.loads(proc.stdout)
        except subprocess.TimeoutExpired:
            row = dict(
                error="wall_timeout",
                timeout_seconds=180,
                taxa=n,
                seed=seed,
                strategy=strategy,
            )
        row["process_seconds"] = time.perf_counter() - begin
        path.write_text(json.dumps(row, indent=2, default=str) + "\n")
        print(path.name, row.get("score"), row.get("error", ""), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["run", "worker", "profile"])
    parser.add_argument("--taxa", type=int, default=30)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--strategy", default="short")
    args = parser.parse_args()
    if args.mode == "run":
        run_all()
    else:
        result = (
            worker(args.taxa, args.seed, args.strategy)
            if args.mode == "worker"
            else profile(args.taxa, args.strategy)
        )
        print(json.dumps(result, default=str))
