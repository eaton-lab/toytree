"""Compare joint threshold moves with Gibbs on frozen stress cases and fresh SBC.

Fits and scores are separate stages. Cache identities depend on numerical code,
inputs, controls and environment, never documentation. Saved draws remain in the
ignored cache; the tracked report contains compact paired diagnostics. Run with
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 to avoid nested BLAS parallelism.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src.traits._threshold_execution import provenance
from validation.pcm_inference.run_validation import StripDocstrings, task_tree
from validation.pcm_inference.threshold_validation import generate_threshold_case

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def clean(value):
    """Use JSON null for undefined diagnostics, retaining every failed fit."""
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (tuple, list, np.ndarray)):
        return [clean(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    return value


def digest(value):
    """Hash portable JSON configuration with stable key order."""
    return hashlib.sha256(json.dumps(clean(value), sort_keys=True).encode()).hexdigest()


def source_provenance():
    """Hash production numerical code and the study, excluding docs and results."""
    files = sorted((ROOT / "toytree").rglob("*.py"))
    # New tasks also hash research engines outside the installed package.
    # Historical manifests keep their original source identities.
    files += sorted((HERE / "research").rglob("*.py"))
    files += [
        Path(__file__),
        HERE / "threshold_validation.py",
        HERE / "run_validation.py",
    ]
    hashes = {}
    for path in sorted(files):
        source = path.read_text()
        try:
            source = ast.dump(StripDocstrings().visit(ast.parse(source)))
        except SyntaxError:
            # Legacy scratch files may not parse; never silently omit them.
            source = "unparsed:" + source
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(
            source.encode()
        ).hexdigest()
    environment = provenance()
    environment.update(pandas=pd.__version__, toytree=toytree.__version__)
    return dict(
        environment=environment,
        source_files=hashes,
        source_sha256=digest(hashes),
        hash_kind="python_ast_without_docstrings",
    )


def cases(mode):
    """Return frozen stress cases plus independently generated prior experiments."""
    frozen = json.loads((HERE / "fixtures/threshold_blocked_cases.json").read_text())
    selected = frozen["cases"] if mode == "confirmation" else frozen["cases"][::4]
    result = [dict(c, cohort="stress") for c in selected]
    # The fresh cohort is not selected on data, truth, or either sampler's results.
    for index in range(24 if mode == "confirmation" else 4):
        streams = np.random.SeedSequence([20261001, index]).spawn(2)
        tree, units, shape = task_tree(16, index, int(streams[0].generate_state(1)[0]))
        scenario = ("binary_sbc", "ordered_sbc", "missing_zero_sbc")[index % 3]
        case = generate_threshold_case(
            tree, units, scenario, np.random.default_rng(streams[1])
        )
        result.append(
            dict(
                id=f"fresh_sbc/{scenario}/{index}",
                cohort="calibration",
                shape=shape,
                branch_units=units,
                newick=case["tree"].write(None, dist_formatter="%.17g"),
                labels=case["labels"],
                priors=case["priors"],
                observed=[
                    None if not np.isfinite(x) else int(x) for x in case["observed"]
                ],
                truth_liabilities=case["liabilities"].tolist(),
                truth_cuts=case["cuts"].tolist(),
            )
        )
    return result


def make_tasks(mode, cache):
    """Bind each input and independent sampler stream to a source-specific cache."""
    source = source_provenance()
    tasks = []
    for case in cases(mode):
        for sampler in ("gibbs", "blocked"):
            controls = dict(nchains=4, nsteps=10000, burnin=2000, thin=4)
            if case["cohort"] == "calibration":
                controls.update(nsteps=4000, burnin=1000, thin=2)
            if mode == "quick":
                controls.update(nsteps=2000, burnin=500, thin=2)
            seed = int(digest([20261002, case["id"], sampler])[:16], 16)
            task = dict(
                case=case,
                sampler=sampler,
                controls=controls,
                seed=seed,
                provenance=source,
            )
            task["key"] = digest(task)
            task["path"] = str(cache / (task["key"] + ".json"))
            tasks.append(task)
    return tasks


def fit_task(task):
    """Run one fit, retain samples and uncertainty, and atomically publish results."""
    path = Path(task["path"])
    if path.exists():
        record = json.loads(path.read_text())
        archive = path.with_suffix(".npz")
        if (
            record["key"] == task["key"]
            and archive.exists()
            and hashlib.sha256(archive.read_bytes()).hexdigest()
            == record["draw_sha256"]
        ):
            return task["case"]["id"], task["sampler"], "cached"
        raise ValueError(f"Corrupt cached task: {path}")
    case = task["case"]
    tree = toytree.tree(case["newick"])
    data = pd.Series(
        [None if s is None else case["labels"][s] for s in case["observed"]], name="X"
    )
    data.attrs["metadata"] = {
        "state_labels": tuple(case["labels"]),
        "value_kind": "categorical",
    }
    start = time.perf_counter()
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        len(case["labels"]),
        priors=case["priors"],
        sampler=task["sampler"],
        seed=task["seed"],
        **task["controls"],
    )
    seconds = time.perf_counter() - start
    parameters = fit.parameter_summary.loc[~fit.parameter_summary.fixed].to_dict(
        "index"
    )
    diag = fit.diagnostics.loc[~fit.diagnostics.fixed]
    record = dict(
        key=task["key"],
        task=task,
        seconds=seconds,
        complete=fit.complete,
        converged=fit.converged,
        parameters=parameters,
        mixing=dict(
            max_rhat=diag.rhat.max(),
            min_bulk_ess=diag.ess_bulk.min(),
            min_tail_ess=diag.ess_tail.min(),
        ),
        chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
        execution_provenance=fit.execution_provenance,
        ancestral=[],
        calibration={},
    )
    if fit.complete:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            ancestral = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, len(case["labels"]), model_fit=fit
            )
        probs = ancestral["probability_diagnostics"]
        for node in range(tree.ntips, tree.nnodes):
            row = probs.loc[node]
            record["ancestral"].append(
                dict(
                    node=node,
                    probability=row["mean"].tolist(),
                    mcse=row.mcse_mean.tolist(),
                )
            )
        if case["cohort"] == "calibration":
            # One retained sample per independent chain yields coarse rank bins 0..4.
            rng = np.random.default_rng(np.random.SeedSequence([task["seed"], 91]))
            indices = rng.integers(
                fit.root_draws.shape[1], size=fit.root_draws.shape[0]
            )
            quantities = {
                "root_liability": (fit.root_draws, case["truth_liabilities"][-1])
            }
            if len(case["truth_cuts"]) > 1:
                quantities["log_gap[0]"] = (
                    np.log(fit.threshold_draws[:, :, 1]),
                    np.log(case["truth_cuts"][1]),
                )
            for name, (draws, truth) in quantities.items():
                row = parameters[name]
                record["calibration"][name] = dict(
                    covered=row["lower"] <= truth <= row["upper"],
                    rank=int(np.sum(draws[np.arange(len(indices)), indices] < truth)),
                    error=(row["mean"] - truth)
                    / (
                        np.sqrt(case["branch_units"]) if name == "root_liability" else 1
                    ),
                )
    path.parent.mkdir(parents=True, exist_ok=True)
    archive = path.with_suffix(".npz")
    temporary = archive.with_suffix(".tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(
            stream,
            liabilities=fit.group_liability_draws,
            thresholds=fit.threshold_draws,
            node_groups=fit.node_groups,
            sample_steps=fit.sample_steps,
        )
    temporary.replace(archive)
    record["draw_sha256"] = hashlib.sha256(archive.read_bytes()).hexdigest()
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(clean(record), sort_keys=True, allow_nan=False))
    temporary.replace(path)
    return case["id"], task["sampler"], fit.converged


def score(tasks):
    """Score cached summaries only; never call fitting or replace unsuccessful runs."""
    if not tasks or len(tasks) % 2:
        raise ValueError("Scoring requires a nonempty set of paired tasks.")
    records = []
    for task in tasks:
        path = Path(task["path"])
        if not path.exists():
            raise ValueError(
                f'Missing task; run the fit stage first: {task["case"]["id"]} '
                f'{task["sampler"]}'
            )
        record = json.loads(path.read_text())
        if (
            record["key"] != task["key"]
            or digest(
                {k: v for k, v in record["task"].items() if k not in ("key", "path")}
            )
            != task["key"]
            or digest({k: v for k, v in task.items() if k not in ("key", "path")})
            != task["key"]
        ):
            raise ValueError("Task provenance mismatch.")
        records.append(record)
    cohorts = {}
    pairs = []
    for cohort in ("stress", "calibration"):
        cohorts[cohort] = {}
        for sampler in ("gibbs", "blocked"):
            group = [
                r
                for r in records
                if r["task"]["case"]["cohort"] == cohort
                and r["task"]["sampler"] == sampler
            ]
            calibration = {}
            for parameter in ("root_liability", "log_gap[0]"):
                values = [
                    r["calibration"][parameter]
                    for r in group
                    if parameter in r["calibration"]
                ]
                if values:
                    errors = np.array([v["error"] for v in values])
                    calibration[parameter] = dict(
                        n=len(values),
                        covered=sum(v["covered"] for v in values),
                        rank_counts=np.bincount(
                            [v["rank"] for v in values], minlength=5
                        ).tolist(),
                        bias=errors.mean(),
                        rmse=np.sqrt(np.mean(errors**2)),
                    )
            cohorts[cohort][sampler] = dict(
                n=len(group),
                complete=sum(r["complete"] for r in group),
                converged=sum(r["converged"] for r in group),
                total_seconds=sum(r["seconds"] for r in group),
                calibration=calibration,
            )
    for base, blocked in zip(records[::2], records[1::2]):
        if (
            base["task"]["case"]["id"] != blocked["task"]["case"]["id"]
            or base["task"]["sampler"] != "gibbs"
            or blocked["task"]["sampler"] != "blocked"
        ):
            raise ValueError(
                "Expected paired Gibbs/blocked records for the same dataset."
            )
        parameters = {}
        for name, a in base["parameters"].items():
            b = blocked["parameters"][name]
            mcse = (
                np.hypot(a["mcse_mean"], b["mcse_mean"])
                if a["mcse_mean"] is not None and b["mcse_mean"] is not None
                else np.nan
            )
            speed = (
                (b["ess_bulk"] / blocked["seconds"]) / (a["ess_bulk"] / base["seconds"])
                if a["ess_bulk"] and b["ess_bulk"]
                else None
            )
            parameters[name] = dict(
                gibbs_mean=a["mean"],
                blocked_mean=b["mean"],
                difference_mcse=(
                    abs(b["mean"] - a["mean"]) / mcse
                    if a["mean"] is not None
                    and b["mean"] is not None
                    and np.isfinite(mcse)
                    and mcse > 0
                    else None
                ),
                bulk_ess_per_second_ratio=speed,
                gibbs_rhat=a["rhat"],
                blocked_rhat=b["rhat"],
            )
        differences = []
        scaled = []
        undefined = 0
        for a, b in zip(base["ancestral"], blocked["ancestral"]):
            for pa, pb, ma, mb in zip(
                a["probability"], b["probability"], a["mcse"], b["mcse"]
            ):
                differences.append(abs(pa - pb))
                if ma is None or mb is None:
                    undefined += 1
                elif ma or mb:
                    scaled.append(abs(pa - pb) / np.hypot(ma, mb))
        pairs.append(
            dict(
                id=base["task"]["case"]["id"],
                cohort=base["task"]["case"]["cohort"],
                shape=base["task"]["case"]["shape"],
                gibbs_converged=base["converged"],
                blocked_converged=blocked["converged"],
                gibbs_mixing=base["mixing"],
                blocked_mixing=blocked["mixing"],
                runtime_ratio=blocked["seconds"] / base["seconds"],
                parameters=parameters,
                ancestral_probability_max_difference=max(differences, default=None),
                ancestral_probability_max_difference_mcse=max(scaled, default=None),
                ancestral_probability_undefined_mcse=undefined,
            )
        )
    speed_summary = {}
    for cohort in cohorts:
        rows = [p for p in pairs if p["cohort"] == cohort]
        speeds = [
            v["bulk_ess_per_second_ratio"]
            for p in rows
            for v in p["parameters"].values()
            if v["bulk_ess_per_second_ratio"] is not None
        ]
        speed_summary[cohort] = dict(
            median_parameter_bulk_ess_per_second_ratio=np.median(speeds)
            if speeds
            else None,
            min_parameter_bulk_ess_per_second_ratio=min(speeds, default=None),
            max_parameter_bulk_ess_per_second_ratio=max(speeds, default=None),
            median_runtime_ratio=np.median([p["runtime_ratio"] for p in rows])
            if rows
            else None,
        )
    return clean(
        dict(
            provenance=tasks[0]["provenance"],
            scoring_provenance=source_provenance(),
            interpretation=(
                "Stress cases selected on previous Gibbs diagnostics, not calibration. "
                "Fresh prior-generative cohort is small; ranks are coarse. "
                "All failures retained. Timings under task-level multiprocessing; "
                "not an isolated-host speed guarantee."
            ),
            cohorts=cohorts,
            speed_summary=speed_summary,
            pairs=pairs,
            cache_keys=[r["key"] for r in records],
        )
    )


def main():
    """Run reproducible fit and score stages, with process-level task parallelism."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode", choices=("quick", "confirmation"), default="confirmation"
    )
    parser.add_argument("--stage", choices=("fit", "score", "all"), default="all")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-blocked"
    )
    parser.add_argument(
        "--output", type=Path, default=HERE / "results-threshold-blocked.json"
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    cache = args.cache.resolve()
    manifest = cache / f"{args.mode}.manifest"
    if args.stage == "score":
        # Re-score the recorded experiment after code or documentation changes.
        # Its original fit provenance stays attached; score provenance is separate.
        if not manifest.exists():
            parser.error("No saved task manifest; run --stage fit first.")
        tasks = json.loads(manifest.read_text())
        for task in tasks:
            task["path"] = str(cache / (task["key"] + ".json"))
    else:
        tasks = make_tasks(args.mode, cache)
        cache.mkdir(parents=True, exist_ok=True)
        temporary = manifest.with_suffix(".tmp")
        temporary.write_text(json.dumps(clean(tasks), indent=2) + "\n")
        temporary.replace(manifest)
    if args.stage in ("fit", "all"):
        with ProcessPoolExecutor(
            max_workers=args.jobs, mp_context=multiprocessing.get_context("spawn")
        ) as pool:
            futures = [pool.submit(fit_task, t) for t in tasks]
            for index, future in enumerate(as_completed(futures), 1):
                print(f"{index}/{len(tasks)} {future.result()}", flush=True)
    if args.stage in ("score", "all"):
        report = score(tasks)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        print(json.dumps(report["cohorts"], indent=2), flush=True)


if __name__ == "__main__":
    main()
