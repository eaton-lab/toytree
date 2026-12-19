"""Frozen matched-work and matched-time comparisons in isolated processes."""

import hashlib
import importlib.util
import json
import os
import platform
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
from toytree.infer.src.search import _sequence_resume
from toytree.infer.src.search import sequence_search
from toytree.infer.src.search._sequence_nni import LocalNNI

BASE = Path(__file__).parent
spec = importlib.util.spec_from_file_location(
    "recovery_study", BASE.parent / "search_recovery/study.py"
)
prior = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, prior)
LIMITS = {6: (120, 60, 1), 30: (180, 40, 2), 60: (360, 60, 3), 100: (600, 80, 5)}


class Deadline(BaseException):
    """Bypass numerical-error handlers without changing production search."""


def alarm(signum, frame):
    """Stop at the next Python signal-delivery point."""
    raise Deadline()


def incumbents(traceback):
    """Read accepted search state only, including suspended private generators."""
    fits, progress, notes, errors = [], [], [], []
    allowed = {
        "search_sequence_tree",
        "_search_sequence_tree",
        "search_sequence_tree_perturb",
        "_adaptive_search",
        "_run",
    }
    while traceback:
        frame = traceback.tb_frame
        values = frame.f_locals
        if frame.f_code.co_name in allowed and frame.f_globals.get(
            "__name__", ""
        ).startswith("toytree.infer."):
            notes.extend(values.get("notes", []))
            errors.extend(values.get("errors", []))
            fit = values.get("best")
            if isinstance(fit, dict) and "tree" in fit and "log_likelihood" in fit:
                fits.append(fit)
            rows = values.get("rows")
            if rows and "attempt" in rows[0]:
                progress.extend(dict(r) for r in rows)
            session = values.get("session")
            if session is not None and session._driver.gi_frame is not None:
                fit = session._driver.gi_frame.f_locals.get("best")
                if isinstance(fit, dict) and "tree" in fit:
                    fits.append(fit)
        traceback = traceback.tb_next
    return fits, progress, notes, errors


def search_run(tree, alignment, mixture, config):
    """Measure inference; restore instrumentation even after interruption."""
    p, f, seconds = LIMITS[config["n"]]
    seconds = seconds if config["budget"] == "elapsed" else 120
    counts = dict(proposals=0, full_refits=0, local_seconds=0.0, refit_seconds=0.0)
    failures = []
    real_local = LocalNNI.fit
    real_search_fit = sequence_search.fit_sequence_tree
    real_resume_fit = _sequence_resume.fit_sequence_tree

    def measured(call, key, timing):
        def run(*args, **kwargs):
            counts[key] += 1
            begin = time.perf_counter()
            try:
                return call(*args, **kwargs)
            except Exception as error:
                failures.append(dict(operation=key, error=str(error)))
                raise
            finally:
                counts[timing] += time.perf_counter() - begin

        return run

    LocalNNI.fit = measured(real_local, "proposals", "local_seconds")
    sequence_search.fit_sequence_tree = measured(
        real_search_fit, "full_refits", "refit_seconds"
    )
    _sequence_resume.fit_sequence_tree = measured(
        real_resume_fit, "full_refits", "refit_seconds"
    )
    handler = signal.signal(signal.SIGALRM, alarm)
    result, candidates, progress = None, [], []
    row = dict(
        status="returned",
        time_limit=seconds,
        proposal_limit=p,
        refit_limit=f,
        baseline_peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    )
    options = dict(
        rate_mixture=mixture,
        max_rounds=30,
        max_evaluations=p,
        max_refits=f,
        verify_neighbors=True,
        full=True,
    )
    stopped = None
    begin = time.perf_counter()
    try:
        signal.setitimer(signal.ITIMER_REAL, seconds)
        if config["strategy"] == "single":
            result = toytree.infer.search_sequence_tree(tree, alignment, **options)
        else:
            if config["strategy"] == "fixed":
                options.update(
                    max_evaluations_per_attempt=p // 3, max_refits_per_attempt=f // 3
                )
            result = toytree.infer.search_sequence_tree_perturb(
                tree,
                alignment,
                allocation=config["strategy"],
                n_perturbations=2,
                perturbation_steps=3,
                seed=config["seed"] + 300,
                **options,
            )
        stopped = time.perf_counter()
        candidates = [result]
        if "attempts" in result:
            progress = result["attempts"].reset_index().to_dict("records")
        row.update(
            stop=result["stop_reason"],
            complete=bool(result.get("complete", result.get("search_complete", False))),
            errors=result.get("errors", []),
        )
    except Deadline as error:
        stopped = time.perf_counter()
        row.update(status="deadline", stop="elapsed_limit", complete=False)
        candidates, progress, row["captured_warnings"], row["errors"] = incumbents(
            error.__traceback__
        )
    except Exception as error:
        stopped = time.perf_counter()
        row.update(status="failure", stop="exception", complete=False, error=str(error))
        candidates, progress, row["captured_warnings"], row["errors"] = incumbents(
            error.__traceback__
        )
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        row["search_seconds"] = (stopped or time.perf_counter()) - begin
        row["peak_process_rss_mib"] = (
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
        )
        signal.signal(signal.SIGALRM, handler)
        LocalNNI.fit = real_local
        sequence_search.fit_sequence_tree = real_search_fit
        _sequence_resume.fit_sequence_tree = real_resume_fit
    row.update(counts, failures=failures, chunks=progress)
    assert counts["proposals"] <= p and counts["full_refits"] <= f
    if result is not None:
        assert result["proposals"] == counts["proposals"]
        assert result["full_refits"] == counts["full_refits"]
    verified = []
    for fit in candidates:
        actual = prior.score(fit["tree"], alignment, mixture)
        assert abs(actual - fit["log_likelihood"]) < 1e-7
        verified.append((actual, fit["tree"]))
    if verified:
        score, best = max(verified, key=lambda x: x[0])
        row.update(
            score=score,
            tree=best.write(dist_formatter="%.17g"),
            topology=best.get_topology_id(),
        )
    else:
        row["no_incumbent"] = True
    return row


def worker(config):
    """Generate identical inputs and independently rescore every retained tree."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if config["strategy"] == "exhaustive":
            begin = time.perf_counter()
            row = prior.exhaustive(config)
            row["seconds"] = time.perf_counter() - begin
        else:
            truth, alignment, mixture, starts = prior.data(
                config["n"], config["scenario"], config["seed"]
            )
            tree = starts[config["start"]]
            before = tree.write(dist_formatter="%.17g")
            row = search_run(tree, alignment, mixture, config)
            assert before == tree.write(dist_formatter="%.17g")
            if "tree" in row:
                best = toytree.tree(row["tree"])
                row["rf"] = truth.distance.get_treedist_rf(best, normalize=True)
            row["input_hash"] = hashlib.sha256(
                (before + alignment.write()).encode()
            ).hexdigest()
        row.update(
            config=config, warnings=list(dict.fromkeys(str(w.message) for w in caught))
        )
    return row


def configurations():
    """Return a predetermined order, rotating strategies across cases/repeats."""
    configs = []
    for scenario, seed in [("short_internal", 73), ("unequal_gamma", 97)]:
        configs.append(
            dict(
                n=6,
                scenario=scenario,
                seed=seed,
                start="reference",
                strategy="exhaustive",
                budget="reference",
                repetition=0,
            )
        )
    for budget in ("work", "elapsed"):
        for rep in range(1 if budget == "work" else 3):
            for index, n in enumerate(LIMITS):
                for case, (scenario, seed) in enumerate(
                    [("short_internal", 73), ("unequal_gamma", 97)]
                ):
                    for start in ("bionj", "random"):
                        strategies = ["single", "fixed", "adaptive"]
                        offset = (rep + index + case) % 3
                        strategies = strategies[offset:] + strategies[:offset]
                        for strategy in strategies:
                            configs.append(
                                dict(
                                    n=n,
                                    scenario=scenario,
                                    seed=seed,
                                    start=start,
                                    strategy=strategy,
                                    budget=budget,
                                    repetition=rep,
                                )
                            )
    return configs


def freeze():
    """Save immutable settings and production/source fingerprints before outcomes."""
    paths = [
        Path(__file__),
        BASE / "PLAN.md",
        BASE.parent / "search_recovery/study.py",
        *Path("toytree/infer/src").glob("*.py"),
    ]
    hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    target = BASE / "frozen.json"
    if target.exists():
        assert json.loads(target.read_text()) == dict(
            configs=configurations(), hashes=hashes
        )
    else:
        target.write_text(
            json.dumps(dict(configs=configurations(), hashes=hashes), indent=2)
        )
    (BASE / "environment.json").write_text(
        json.dumps(
            dict(
                python=platform.python_version(),
                numpy=np.__version__,
                scipy=scipy.__version__,
                platform=platform.platform(),
                toytree=toytree.__version__,
                threads=1,
            ),
            indent=2,
        )
    )


def run(limit):
    """Resume missing isolated workers without overwriting saved outcomes."""
    freeze()
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    for config in configurations():
        path = BASE / (
            "-".join(
                str(config[k])
                for k in (
                    "budget",
                    "n",
                    "scenario",
                    "seed",
                    "start",
                    "strategy",
                    "repetition",
                )
            )
            + ".json"
        )
        if path.exists():
            continue
        try:
            done = subprocess.run(
                [sys.executable, __file__, "worker", json.dumps(config)],
                env=env,
                capture_output=True,
                text=True,
                timeout=150,
                check=True,
            )
            row = json.loads(done.stdout)
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as error:
            row = dict(
                config=config,
                status="worker_failure",
                error=str(error),
                stderr=str(error.stderr),
            )
        path.write_text(json.dumps(row, indent=2) + "\n")
        print(path.stem, row.get("status", "reference"), flush=True)
        limit -= 1
        if limit == 0:
            break


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    elif sys.argv[1] == "freeze":
        freeze()
    else:
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 10000)
