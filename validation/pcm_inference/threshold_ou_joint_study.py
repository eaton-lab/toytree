"""Paired OU joint-update comparison on a frozen subset of the earlier study.

The first six prior-generative datasets per model include all eight previously
extended failures, plus four controls. Four additional declared stress cases
exercise fixed roots, saturated rates, and uneven categories. All outcomes stay
in the report. Fit and score are separate: score never invokes the fitter.
"""

import argparse
import ast
import hashlib
import json
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_ou_study import (
    ROOT,
    build_tasks,
    generate,
    provenance,
    write_json,
)

VERSION = "ou-joint-study-v1"
INDICES = (0, 1, 2, 3, 4, 5, 98, 103)


def source_record():
    """Include this driver's numerical syntax in the existing source provenance."""
    record = provenance()
    syntax = ast.dump(StripDocstrings().visit(ast.parse(Path(__file__).read_text())))
    record["files"][str(Path(__file__).relative_to(ROOT))] = hashlib.sha256(
        syntax.encode()
    ).hexdigest()
    record["sha256"] = hashlib.sha256(
        json.dumps(
            {"files": record["files"], "environment": record["environment"]},
            sort_keys=True,
        ).encode()
    ).hexdigest()
    return record


def tasks_for(cache, source, mode):
    """Reuse the original generation/fitting seeds, independent of task ordering."""
    parent = argparse.Namespace(mode="confirmation", model="all", cache=cache)
    parents = build_tasks(parent, source)
    result = []
    for task in parents:
        if (
            task["replicate"] not in INDICES
            or task.get("sensitivity")
            or task["category"] == "scaling"
        ):
            continue
        for sampler in ("gibbs", "blocked"):
            identifier = f"{task['id']}-{sampler}"
            result.append(
                {
                    **task,
                    "dataset": task["id"],
                    "id": identifier,
                    "sampler": sampler,
                    "path": str(cache / (identifier + ".json")),
                    "nsteps": 20000 if mode == "confirmation" else 3000,
                    "burnin": 5000 if mode == "confirmation" else 750,
                    "joint_version": VERSION,
                }
            )
    return result


def fit_task(task):
    """Persist scientific summaries, diagnostics, draws, and isolated CPU cost."""
    path = Path(task["path"])
    if path.exists():
        previous = json.loads(path.read_text())
        if previous["task"] != task:
            raise ValueError(f"Cached task differs: {path}")
        return task["id"], "cached"
    record = dict(id=task["id"], task=task, complete=False, converged=False)
    try:
        tree, data, k, settings, truth, details = generate(task)
        record.update(truth=truth, details=details)
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            start, cpu = time.perf_counter(), time.process_time()
            fit = tree.pcm.fit_discrete_threshold_mcmc(
                data,
                k,
                **settings,
                sampler=task["sampler"],
                nchains=4,
                nsteps=task["nsteps"],
                burnin=task["burnin"],
                thin=1,
                seed=task["fitting_seed"],
                njobs=1,
            )
            record.update(
                fit_seconds=time.perf_counter() - start,
                fit_cpu_seconds=time.process_time() - cpu,
                complete=fit.complete,
                converged=fit.converged,
                summary=fit.summary.reset_index().to_dict("records"),
                chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
                execution_provenance=fit.execution_provenance,
            )
            if not fit.complete:
                raise RuntimeError("Incomplete chains; inspect chain_diagnostics.")
            asr = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, k, model_fit=fit
            )
        np.savez_compressed(
            path.with_suffix(".npz"),
            alpha=fit.alpha_draws,
            optima=fit.optimum_draws,
            root=fit.root_draws,
            thresholds=fit.threshold_draws,
        )
        record.update(
            probability_diagnostics=asr["probability_diagnostics"]
            .reset_index()
            .to_dict("records"),
            warnings=[str(w.message) for w in captured],
        )
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    write_json(path, record)
    return task["id"], record.get(
        "error", f"complete={record['complete']}, converged={record['converged']}"
    )


def diagnostics(record):
    """Distinguish numerical completion, coordinate mixing and probability precision."""
    rows = [r for r in record.get("summary", []) if not r["fixed"]]
    probabilities = [
        r for r in record.get("probability_diagnostics", []) if not r["fixed"]
    ]

    def finite_values(items, key):
        return [r[key] for r in items if r.get(key) is not None and np.isfinite(r[key])]

    bulk = finite_values(rows, "ess_bulk")
    tail = finite_values(rows, "ess_tail")
    mcse = finite_values(probabilities, "mcse_mean")
    process = [r for r in rows if not r["quantity"].startswith("liability[")]
    return dict(
        complete=record["complete"],
        converged=record["converged"],
        error=record.get("error"),
        fit_seconds=record.get("fit_seconds"),
        fit_cpu_seconds=record.get("fit_cpu_seconds"),
        minimum_bulk_ess=min(bulk, default=None),
        minimum_tail_ess=min(tail, default=None),
        minimum_bulk_ess_per_cpu_second=min(bulk) / record["fit_cpu_seconds"]
        if bulk
        else None,
        probabilities_passed=bool(record.get("complete"))
        and not record.get("error")
        and "probability_diagnostics" in record
        and all(r["status"] == "passed" for r in probabilities),
        probability_check_failures=sum(r["status"] != "passed" for r in probabilities),
        undefined_probability_mcse=sum(
            r.get("mcse_mean") is None for r in probabilities
        ),
        maximum_defined_probability_mcse=max(mcse, default=None),
        parameters=[
            {
                k: r[k]
                for k in (
                    "quantity",
                    "mean",
                    "sd",
                    "ess_bulk",
                    "ess_tail",
                    "rhat",
                    "mcse_mean",
                    "status",
                )
            }
            for r in process
        ],
    )


def score(manifest, cache, output):
    """Re-score archived fit summaries only, preserving missing/failed outcomes."""
    pairs, missing = {}, []
    for task in manifest["tasks"]:
        path = cache / Path(task["path"]).name
        if not path.exists():
            missing.append(task["id"])
            continue
        record = json.loads(path.read_text())
        if record["task"] != task:
            raise ValueError(f"Cached task differs: {path}")
        pairs.setdefault(task["dataset"], {})[task["sampler"]] = diagnostics(record)
    for pair in pairs.values():
        if all(s in pair for s in ("gibbs", "blocked")):
            g, b = pair["gibbs"], pair["blocked"]
            x, y = (
                g["minimum_bulk_ess_per_cpu_second"],
                b["minimum_bulk_ess_per_cpu_second"],
            )
            pair["minimum_ess_per_cpu_second_ratio"] = y / x if x and y else None
            # Compare parameter means with combined reported Monte Carlo error;
            # this is descriptive when mixing fails, not an accuracy certificate.
            grows = {r["quantity"]: r for r in g["parameters"]}
            pair["parameter_mean_differences"] = [
                dict(
                    quantity=r["quantity"],
                    difference=r["mean"] - grows[r["quantity"]]["mean"],
                    combined_mcse=float(
                        np.hypot(r["mcse_mean"], grows[r["quantity"]]["mcse_mean"])
                    )
                    if r["mcse_mean"] is not None
                    and grows[r["quantity"]]["mcse_mean"] is not None
                    else None,
                )
                for r in b["parameters"]
            ]
    totals = {}
    for sampler in ("gibbs", "blocked"):
        selected = [p[sampler] for p in pairs.values() if sampler in p]
        totals[sampler] = dict(
            tasks=len(selected),
            complete=sum(r["complete"] for r in selected),
            coordinate_passes=sum(r["converged"] for r in selected),
            probability_passes=sum(r["probabilities_passed"] for r in selected),
        )
    ratios = [
        p["minimum_ess_per_cpu_second_ratio"]
        for p in pairs.values()
        if p.get("minimum_ess_per_cpu_second_ratio") is not None
    ]
    write_json(
        output,
        dict(
            version=VERSION,
            mode=manifest["mode"],
            source=manifest["source"],
            selection=list(INDICES),
            totals=totals,
            missing=missing,
            pairs=pairs,
            median_minimum_ess_per_cpu_second_ratio=float(np.median(ratios))
            if ratios
            else None,
        ),
    )
    print(json.dumps(totals, indent=2), flush=True)


def main():
    """Run cached fit tasks or score the existing manifest without refitting."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["fit", "score"], required=True)
    parser.add_argument("--mode", choices=["quick", "confirmation"], default="quick")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    args.cache = args.cache.resolve()
    manifest_path = args.cache / "manifest.json"
    if args.stage == "score":
        if args.output is None:
            parser.error("--score requires --output")
        score(json.loads(manifest_path.read_text()), args.cache, args.output)
        return
    source = source_record()
    manifest = dict(
        version=VERSION,
        mode=args.mode,
        source=source,
        tasks=tasks_for(args.cache, source, args.mode),
    )
    if manifest_path.exists() and json.loads(manifest_path.read_text()) != manifest:
        raise ValueError("Manifest differs; use a fresh cache.")
    write_json(manifest_path, manifest)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(fit_task, task) for task in manifest["tasks"]]
        for future in as_completed(futures):
            print(*future.result(), flush=True)


if __name__ == "__main__":
    main()
