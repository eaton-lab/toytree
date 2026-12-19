"""Private optional NUTS comparisons with cached fits and independent scoring.

Use --suite reference before benchmark. Frozen inputs, priors, seeds, limits
and every failure remain in the manifest. Score-only never imports Pyro or
refits models. Task processes isolate runtime memory measurements and RNGs.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import resource
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np

from toytree.pcm.src.threshold._threshold_probabilities import conditional_category_draws
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _fit
from validation.pcm_inference.compare_threshold_samplers import (
    clean,
    digest,
    source_provenance,
)
from validation.pcm_inference.research.threshold._threshold_pyro import (
    sample_threshold_nuts,
)
from validation.pcm_inference.run_validation import StripDocstrings, write_json
from validation.pcm_inference.threshold_pruning_posterior_reference import reference
from validation.pcm_inference.threshold_pruning_posterior_study import (
    cases,
    make_model,
    score_task,
)

HERE = Path(__file__).resolve().parent
PLAN = dict(
    version=1,
    estimators=["pyro_nuts", "gibbs", "blocked"],
    scope="Private CPU float64 prototype, no public method or required dependency.",
    selection=(
        "All five frozen posterior-reference cases and both original 16-tip "
        "benchmarks; retain every failure."
    ),
    accuracy=(
        "Same independent moments, quantiles, cross moments and ancestral "
        "probabilities as the pruning study; discrepancy <= 6 MCSE + 2e-7."
    ),
    diagnostics=(
        "Rank Rhat <= 1.01, bulk/tail ESS >= 400; NUTS additionally requires "
        "no divergences. Native and common checks are both retained."
    ),
    costs=(
        "Same chains and iteration counts, 180 seconds per NUTS chain, full "
        "setup/warmup included in runtime; empirical efficiency is ESS per "
        "second."
    ),
    interpretation=(
        "Finite reference checks, not population-level SBC, interval coverage "
        "or evidence of GPU/large-tree readiness."
    ),
)
MODES = dict(
    quick=dict(nchains=4, nsteps=600, burnin=150, thin=1),
    confirmation=dict(nchains=4, nsteps=3000, burnin=600, thin=1),
)


def provenance():
    """Hash numerical source/environment; prose edits do not invalidate fits."""
    result = source_provenance()
    for name in ("pyro-ppl", "torch"):
        try:
            result["environment"][name] = version(name)
        except PackageNotFoundError:
            result["environment"][name] = None
    for path in (
        Path(__file__),
        HERE / "threshold_pruning_posterior_reference.py",
        HERE / "threshold_pruning_posterior_study.py",
        HERE / "threshold_move_study.py",
    ):
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def evaluate_task(task):
    """Persist draws, NUTS diagnostics and incomplete trajectories independently."""
    path = Path(task["path"])
    if path.exists():
        old = json.loads(path.read_text())
        if old["identity"] != task["identity"]:
            raise ValueError("NUTS cache identity mismatch.")
        if old.get("complete") and not path.with_suffix(".npz").exists():
            raise ValueError("NUTS cache arrays are missing.")
        return dict(id=task["id"], cached=True)
    start = time.perf_counter()
    record = dict(
        identity=task["identity"], complete=False, converged=False, error=None
    )
    try:
        model, node = make_model(task["case"])
        controls = task["controls"]
        if task["backend"] == "pyro_nuts":
            fit = sample_threshold_nuts(
                model,
                num_chains=controls["nchains"],
                num_samples=controls["nsteps"] - controls["burnin"],
                warmup_steps=controls["burnin"],
                seed=task["seed"],
                **task["nuts_controls"],
            )
            index = fit.nodes.index(node)
            logs, cuts = fit.log_gap_draws, fit.threshold_draws
            means = fit.liability_draws[:, :, index]
            second = means**2
            probabilities = fit.probability_draws[:, :, index]
            record.update(
                chain_diagnostics=fit.backend.chains.to_dict("records"),
                settings=fit.backend.settings,
                coordinate_diagnostics=fit.backend.diagnostics.to_dict("records"),
                chain_seeds=fit.backend.chain_seeds,
            )
        else:
            fit = _fit(model, **controls, seed=task["seed"], sampler=task["backend"])
            logs = np.log(np.diff(fit.threshold_draws, axis=2))
            cuts = fit.threshold_draws
            group = model.node_groups[node]
            means = np.asarray(fit.group_liability_draws[:, :, group])
            second = means**2
            probabilities, _ = conditional_category_draws(model, fit, group)
            record["chain_diagnostics"] = fit.chain_diagnostics.to_dict("records")
        arrays = dict(
            logs=logs,
            cuts=cuts,
            ancestor=means,
            ancestor_second=second,
            probabilities=probabilities,
        )
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(path.with_suffix(".npz"), **arrays)
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            parameter_summary=fit.summary.reset_index().to_dict("records"),
            retained_array_bytes=sum(v.nbytes for v in arrays.values()),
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


def score_manifest(manifest_path, output):
    """Assess saved draws with the existing independent posterior-function gates."""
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
            raise ValueError("NUTS cache identity mismatch during scoring.")
        row = score_task(task, record, manifest["references"].get(task["case"]["id"]))
        row["coordinate_diagnostics"] = record.get("coordinate_diagnostics")
        row["chain_seeds"] = record.get("chain_seeds")
        rows.append(row)
    summary = {}
    for backend in PLAN["estimators"]:
        selected = [r for r in rows if r["backend"] == backend]
        checked = [
            s
            for r in selected
            for s in r["statistics"].values()
            if s["target"] is not None
        ]
        summary[backend] = dict(
            cases=len(selected),
            complete=sum(r["complete"] for r in selected),
            converged=sum(r["converged"] for r in selected),
            reference_passed=sum(r["passed"] for r in selected),
            function_checks=len(checked),
            function_checks_passed=sum(s["passed"] for s in checked),
            seconds=sum(r["seconds"] or 0 for r in selected),
        )
    result = clean(
        dict(
            plan=manifest["plan"],
            controls=manifest["controls"],
            nuts_controls=manifest["nuts_controls"],
            provenance={
                k: v for k, v in manifest["provenance"].items() if k != "source_files"
            },
            summary=summary,
            cases=rows,
            references=manifest["references"],
        )
    )
    write_json(Path(output), result)
    return result


def main():
    """Run isolated fit tasks or reuse their saved arrays without optional imports."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("fit", "score", "all"), default="all")
    parser.add_argument(
        "--suite", choices=("reference", "benchmark"), default="reference"
    )
    parser.add_argument("--mode", choices=tuple(MODES), default="confirmation")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=HERE / "cache-v1-pyro-nuts")
    args = parser.parse_args()
    if args.stage != "score":
        if args.workers < 1:
            parser.error("workers must be positive")
        selected = (
            cases("one") + cases("multi")
            if args.suite == "reference"
            else cases("benchmark")
        )
        controls = dict(MODES[args.mode])
        if args.suite == "benchmark":
            controls.update(nsteps=1500, burnin=300)
        nuts_controls = dict(
            target_accept_prob=0.9,
            max_tree_depth=8,
            full_mass=False,
            max_seconds=180.0,
            max_draw_memory_mb=256.0,
        )
        source, tasks, refs = provenance(), [], {}
        for index, case in enumerate(selected):
            if args.suite == "reference":
                refs[case["id"]] = reference(case)
            for backend in PLAN["estimators"]:
                # Distinct repeatable fit streams, independent of worker ordering.
                seed = 483022 + index
                identity = digest(
                    dict(
                        case=case,
                        backend=backend,
                        controls=controls,
                        nuts_controls=nuts_controls,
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
                        nuts_controls=nuts_controls,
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
                nuts_controls=nuts_controls,
                provenance=source,
                tasks=tasks,
                references=refs,
            ),
        )
        with ProcessPoolExecutor(
            max_workers=args.workers,
            max_tasks_per_child=1,
            mp_context=multiprocessing.get_context("spawn"),
        ) as pool:
            futures = [pool.submit(evaluate_task, t) for t in tasks]
            for index, future in enumerate(as_completed(futures), 1):
                print(index, "/", len(tasks), future.result(), flush=True)
    if args.stage != "fit":
        print(
            json.dumps(score_manifest(args.manifest, args.output)["summary"], indent=2)
        )


if __name__ == "__main__":
    main()
