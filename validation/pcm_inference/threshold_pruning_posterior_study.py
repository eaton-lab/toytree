"""Posterior-reference checks and matched-cost comparisons for pruning sampling.

Run one-gap validation before the multi-gap and larger-tree panels. Every fit
and failure is cached separately, while scoring uses saved arrays only.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import resource
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src._shared._mcmc_diagnostics import chain_diagnostics
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_probabilities import conditional_category_draws
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _fit
from validation.pcm_inference.compare_threshold_samplers import (
    clean,
    digest,
    source_provenance,
)
from validation.pcm_inference.research.threshold._threshold_pruning_sampler import (
    sample_pruning_chains,
)
from validation.pcm_inference.run_validation import StripDocstrings, write_json
from validation.pcm_inference.threshold_move_study import generate_case
from validation.pcm_inference.threshold_pruning_posterior_reference import reference

HERE = Path(__file__).resolve().parent
PLAN = dict(
    version=1,
    sequence=["one", "multi", "benchmark"],
    estimators=["pruning", "pruning_tight", "gibbs", "blocked"],
    selection=(
        "All prespecified inputs and failures retained; no favorable- "
        "data selection."
    ),
    accuracy=(
        "Means, second moments, ancestral probabilities, marginal CDFs "
        "at independent quantiles; multi-gap cross moments and joint "
        "median CDF."
    ),
    gates=(
        "Execution complete; parameter Rhat <= 1.01 and bulk/tail ESS "
        ">= 400; reference discrepancies <= 6 MCSE + 2e-7."
    ),
    root="Match fixed versus proper Normal root; diffusion one and first cut zero.",
    benchmark=(
        "Reference-sized trees plus independent 16-tip balanced and "
        "asymmetric inputs; no claims of large-tree readiness."
    ),
    interpretation=(
        "A finite suite of posterior reference checks, not population- "
        "level SBC or interval coverage."
    ),
)
MODES = dict(
    quick=dict(nchains=4, nsteps=600, burnin=150, thin=1),
    confirmation=dict(nchains=4, nsteps=3000, burnin=600, thin=1),
)


def provenance():
    """Hash numerical source, study and independent targets, excluding prose."""
    result = source_provenance()
    for path in (
        Path(__file__),
        HERE / "threshold_pruning_posterior_reference.py",
        HERE / "threshold_move_study.py",
    ):
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def cases(suite):
    """Return frozen inputs for the staged comparison, independent of outcomes."""
    base = dict(
        nstates=3,
        root_mean=0.3,
        root_sd=1.2,
        root_fixed=None,
        stem=0.0,
        log_gap_mean=-0.5,
        log_gap_sd=0.5,
        times=[0.6, 1.1, 1.8],
        states=[0, 1, 2],
    )
    if suite == "one":
        return [
            dict(base, id="one_free", suite=suite),
            dict(base, id="one_fixed", root_fixed=0.2, suite=suite),
            dict(base, id="one_clade", stem=0.4, suite=suite),
        ]
    if suite == "multi":
        base.update(
            nstates=4,
            root_mean=0.0,
            root_sd=1.0,
            times=[0.6, 1.1, 1.8, 2.3],
            states=[0, 1, 2, 3],
        )
        return [
            dict(base, id="two_free", suite=suite),
            dict(
                base,
                id="two_missing_clade",
                stem=0.4,
                states=[0, 1, -1, 3],
                suite=suite,
            ),
        ]
    result = []
    for shape in (0, 1):
        case = generate_case(
            f"posterior_benchmark/16/{shape}",
            n=16,
            shape=shape,
            k=3,
            fixed=False,
            scenario="prior",
            seed=[20261003, 16, shape],
            units=1.0,
        )
        case.update(suite=suite, nstates=3)
        result.append(case)
    return result


def make_model(case):
    """Construct the common model and an ancestor shared by all estimators."""
    if "newick" in case:
        tree = toytree.tree(case["newick"])
        return ThresholdTreeModel(
            tree,
            pd.Series(case["observed"], dtype=float),
            case["nstates"],
            priors=case["priors"],
            root_state=case.get("root_fixed"),
        ), tree.nnodes - 1
    tips = ",".join(f"t{i}:{t:.17g}" for i, t in enumerate(case["times"]))
    newick = (
        f"({tips});"
        if not case["stem"]
        else f"(({tips}):{case['stem']:.17g},missing:1.);"
    )
    tree = toytree.tree(newick)
    data = pd.Series(
        {f"t{i}": np.nan if s < 0 else s for i, s in enumerate(case["states"])}
    )
    node = tree.ntips if case["stem"] else tree.nnodes - 1
    model = ThresholdTreeModel(
        tree,
        data,
        case["nstates"],
        root_state=case["root_fixed"],
        priors={
            k: case[k] for k in ("root_mean", "root_sd", "log_gap_mean", "log_gap_sd")
        },
    )
    return model, node


def evaluate_task(task):
    """Save identified fits, conditional functions and failures."""
    path = Path(task["path"])
    arrays_path = path.with_suffix(".npz")
    if path.exists():
        old = json.loads(path.read_text())
        if old["identity"] != task["identity"]:
            raise ValueError("Posterior cache identity mismatch.")
        if old.get("complete") and not arrays_path.exists():
            raise ValueError("Posterior cache arrays are missing.")
        return dict(id=task["id"], cached=True)
    record = dict(
        identity=task["identity"], complete=False, converged=False, error=None
    )
    start = time.perf_counter()
    try:
        model, node = make_model(task["case"])
        backend = task["backend"]
        if backend.startswith("pruning"):
            quadrature = dict(max_seconds=10.0, max_memory_mb=256.0)
            if backend == "pruning_tight":
                quadrature.update(
                    loglik_tolerance=1e-8,
                    probability_tolerance=1e-8,
                    moment_tolerance=1e-7,
                    tail_tolerance=1e-8,
                    max_order=48,
                )
            fit = sample_pruning_chains(
                model,
                **task["controls"],
                seed=task["seed"],
                quadrature=quadrature,
                max_seconds=180.0,
            )
            index = fit.nodes.index(node)
            logs, cuts = fit.log_gap_draws, fit.threshold_draws
            means = fit.conditional_means[:, :, index]
            seconds = fit.conditional_variances[:, :, index] + means**2
            probabilities = fit.conditional_probabilities[:, :, index]
            arrays_bytes = fit.settings["retained_array_bytes"]
        else:
            fit = _fit(model, **task["controls"], seed=task["seed"], sampler=backend)
            group = model.node_groups[node]
            logs = np.log(np.diff(fit.threshold_draws, axis=2))
            cuts = fit.threshold_draws
            means = np.asarray(fit.group_liability_draws[:, :, group])
            seconds = means**2
            probabilities, _ = conditional_category_draws(model, fit, group)
            arrays_bytes = fit.group_liability_draws.nbytes + fit.threshold_draws.nbytes
        arrays = dict(
            logs=logs,
            cuts=cuts,
            ancestor=means,
            ancestor_second=seconds,
            probabilities=probabilities,
        )
        np.savez_compressed(arrays_path, **arrays)
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            parameter_summary=fit.summary.reset_index().to_dict("records"),
            chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
            retained_array_bytes=arrays_bytes,
        )
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record.update(
        seconds=time.perf_counter() - start,
        peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    )
    write_json(path, clean(record))
    return dict(
        id=task["id"],
        complete=record["complete"],
        converged=record["converged"],
        error=record["error"],
        seconds=record["seconds"],
    )


def statistic(values, target=None):
    """Compare posterior function estimates using their own chain autocorrelation."""
    values = np.asarray(values, float)
    mean = float(values.mean())
    constant = np.all(values == values.flat[0])
    diagnostics = (
        dict(mcse_mean=0.0, rhat=None, ess_mean=None)
        if constant
        else chain_diagnostics(values)
    )
    error = None if target is None else abs(mean - target)
    passed = (
        None
        if target is None
        else bool(
            np.isfinite(diagnostics["mcse_mean"])
            and error <= 6 * diagnostics["mcse_mean"] + 2e-7
        )
    )
    return dict(
        mean=mean,
        target=target,
        error=error,
        passed=passed,
        constant=bool(constant),
        **diagnostics,
    )


def score_task(task, record, ref):
    """Read saved arrays to assess posterior accuracy and precision per second."""
    row = dict(
        id=task["id"],
        case=task["case"]["id"],
        suite=task["case"]["suite"],
        backend=task["backend"],
        complete=record.get("complete", False),
        converged=record.get("converged", False),
        error=record.get("error"),
        seconds=record.get("seconds"),
        peak_rss_mib=record.get("peak_rss_mib"),
        retained_array_bytes=record.get("retained_array_bytes"),
        passed=False,
        statistics={},
        chain_diagnostics=record.get("chain_diagnostics"),
    )
    if not row["complete"]:
        return row
    with np.load(Path(task["path"]).with_suffix(".npz")) as arrays:
        logs, cuts, means, seconds, probs = [
            arrays[k]
            for k in ("logs", "cuts", "ancestor", "ancestor_second", "probabilities")
        ]
    target = ref["target"] if ref else None
    stats = {}
    quantities = {f"log_gap[{i}]": logs[:, :, i] for i in range(logs.shape[-1])}
    quantities.update(
        {f"threshold[{i+1}]": cuts[:, :, i + 1] for i in range(logs.shape[-1])}
    )
    for name, values in quantities.items():
        stats[name] = statistic(values, target["means"][name] if ref else None)
        stats[name + "^2"] = statistic(
            values**2, target["seconds"][name] if ref else None
        )
    stats["ancestor"] = statistic(means, target["means"]["ancestor"] if ref else None)
    stats["ancestor^2"] = statistic(
        seconds, target["seconds"]["ancestor"] if ref else None
    )
    for state in range(probs.shape[-1]):
        stats[f"ancestor_probability[{state}]"] = statistic(
            probs[:, :, state], target["probabilities"][state] if ref else None
        )
    if ref:
        for i in range(logs.shape[-1]):
            for p, q in zip((0.025, 0.5, 0.975), ref["quantiles"][f"log_gap[{i}]"]):
                stats[f"log_gap[{i}]_cdf_{p}"] = statistic(
                    (logs[:, :, i] <= q).astype(float), p
                )
                stats[f"log_gap[{i}]_cdf_{p}"].update(
                    reference_quantile=q,
                    sample_quantile=float(np.quantile(logs[:, :, i], p)),
                )
        for i in range(logs.shape[-1]):
            for j in range(i + 1, logs.shape[-1]):
                name = f"log_gap[{i}]*log_gap[{j}]"
                stats[name] = statistic(
                    logs[:, :, i] * logs[:, :, j], target["cross"][name]
                )
        if logs.shape[-1] == 2:
            indicator = (logs[:, :, 0] <= ref["quantiles"]["log_gap[0]"][1]) & (
                logs[:, :, 1] <= ref["quantiles"]["log_gap[1]"][1]
            )
            stats["joint_median_cdf"] = statistic(
                indicator.astype(float), ref["joint_median_probability"]
            )
    # Recompute parameter gates from cached draws; do not trust a saved flag.
    parameter_diagnostics = {
        name: chain_diagnostics(values) for name, values in quantities.items()
    }
    row["parameter_diagnostics"] = parameter_diagnostics
    row["parameter_checks_passed"] = all(
        np.isfinite(d["rhat"])
        and d["rhat"] <= 1.01
        and d["ess_bulk"] >= 400
        and d["ess_tail"] >= 400
        for d in parameter_diagnostics.values()
    )
    row["converged"] = bool(row["converged"] and row["parameter_checks_passed"])
    row.update(
        statistics=stats,
        passed=bool(
            row["converged"] and ref and all(s["passed"] for s in stats.values())
        ),
    )
    row["min_gap_ess_per_second"] = (
        min(stats[f"log_gap[{i}]"]["ess_mean"] or 0.0 for i in range(logs.shape[-1]))
        / row["seconds"]
    )
    row["probability_mcse"] = [
        stats[f"ancestor_probability[{i}]"]["mcse_mean"] for i in range(probs.shape[-1])
    ]

    def standard_deviation(first, second):
        # A fixed ancestor can have a few ulps of negative variance after sums.
        variance = second - first**2
        if variance < -1e-12 * max(1.0, abs(second)):
            raise ValueError("Invalid negative ancestral variance in saved results.")
        return float(np.sqrt(max(0.0, variance)))

    row["ancestral_sd"] = standard_deviation(means.mean(), seconds.mean())
    row["reference_ancestral_sd"] = (
        standard_deviation(target["means"]["ancestor"], target["seconds"]["ancestor"])
        if ref
        else None
    )
    return row


def score_manifest(manifest_path, output):
    """Score only saved fits and references, keeping missing/failed denominators."""
    manifest = json.loads(Path(manifest_path).read_text())
    rows = []
    for task in manifest["tasks"]:
        path = Path(task["path"])
        record = (
            json.loads(path.read_text())
            if path.exists()
            else dict(error="missing task")
        )
        if path.exists() and record["identity"] != task["identity"]:
            raise ValueError("Posterior cache identity mismatch during scoring.")
        ref = manifest["references"].get(task["case"]["id"])
        rows.append(score_task(task, record, ref))
    summary = {}
    for backend in sorted({r["backend"] for r in rows}):
        selected = [r for r in rows if r["backend"] == backend]
        summary[backend] = dict(
            cases=len(selected),
            complete=sum(r["complete"] for r in selected),
            converged=sum(r["converged"] for r in selected),
            reference_passed=sum(r["passed"] for r in selected),
            seconds=sum(r["seconds"] or 0.0 for r in selected),
        )
    # Compare posterior estimates under tighter inner tolerances. Both runs
    # have independent reference checks; a difference is scaled by their MCSEs.
    tolerance = []
    for case in sorted({r["case"] for r in rows}):
        pair = {r["backend"]: r for r in rows if r["case"] == case}
        if "pruning" not in pair or "pruning_tight" not in pair:
            continue
        a, b = pair["pruning"], pair["pruning_tight"]
        differences = []
        if a["complete"] and b["complete"]:
            for name in a["statistics"]:
                x, y = a["statistics"][name], b["statistics"][name]
                difference = abs(x["mean"] - y["mean"])
                differences.append(
                    dict(
                        quantity=name,
                        difference=difference,
                        passed=bool(
                            difference
                            <= 6 * np.hypot(x["mcse_mean"], y["mcse_mean"]) + 2e-7
                        ),
                    )
                )
        tolerance.append(
            dict(
                case=case,
                passed=bool(differences and all(d["passed"] for d in differences)),
                differences=differences,
            )
        )
    result = clean(
        dict(
            plan=manifest["plan"],
            controls=manifest["controls"],
            provenance={
                k: v for k, v in manifest["provenance"].items() if k != "source_files"
            },
            summary=summary,
            cases=rows,
            tolerance_comparison=tolerance,
            references=manifest["references"],
        )
    )
    write_json(Path(output), result)
    return result


def main():
    """Run the requested milestone panel or independently rescore saved tasks."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("evaluate", "score", "all"), default="all")
    parser.add_argument("--suite", choices=("one", "multi", "benchmark"), default="one")
    parser.add_argument("--mode", choices=tuple(MODES), default="confirmation")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-pruning-posterior"
    )
    args = parser.parse_args()
    if args.stage != "score":
        if args.workers < 1:
            parser.error("workers must be positive")
        source, tasks, references = provenance(), [], {}
        controls = MODES[args.mode].copy()
        backends = PLAN["estimators"]
        if args.suite == "benchmark":
            controls.update(nsteps=1500, burnin=300)
            backends = ["pruning", "gibbs", "blocked"]
        for index, case in enumerate(cases(args.suite)):
            if args.suite != "benchmark":
                references[case["id"]] = reference(case)
            for backend in backends:
                seed = 483022 + index
                identity = digest(
                    dict(
                        case=case,
                        backend=backend,
                        controls=controls,
                        seed=seed,
                        source=source,
                    )
                )
                tasks.append(
                    dict(
                        id=f"{case['id']}/{backend}",
                        case=case,
                        backend=backend,
                        controls=controls,
                        seed=seed,
                        identity=identity,
                        path=str((args.cache / f"{identity}.json").resolve()),
                    )
                )
        write_json(
            args.manifest,
            dict(
                plan=PLAN,
                controls=controls,
                provenance=source,
                tasks=tasks,
                references=references,
            ),
        )
        with ProcessPoolExecutor(
            max_workers=args.workers,
            max_tasks_per_child=1,
            mp_context=multiprocessing.get_context("spawn"),
        ) as pool:
            futures = [pool.submit(evaluate_task, task) for task in tasks]
            for index, future in enumerate(as_completed(futures), 1):
                print(index, "/", len(tasks), future.result(), flush=True)
    if args.stage != "evaluate":
        print(
            json.dumps(score_manifest(args.manifest, args.output)["summary"], indent=2)
        )


if __name__ == "__main__":
    main()
