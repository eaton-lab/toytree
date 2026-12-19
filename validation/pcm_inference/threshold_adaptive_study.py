"""Frozen and held-out validation of private adaptive threshold quadrature.

Each task runs in a fresh process to measure its own peak RSS. Evaluation and
scoring are separate stages; scoring never reconstructs a model or refits.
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
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.compare_threshold_samplers import clean, digest
from validation.pcm_inference.research.threshold._threshold_adaptive import (
    VERSION,
    adaptive_prune_threshold,
)
from validation.pcm_inference.run_validation import StripDocstrings, write_json
from validation.pcm_inference.threshold_move_study import generate_case
from validation.pcm_inference.threshold_pruning_study import (
    HERE,
    study_cases,
)
from validation.pcm_inference.threshold_pruning_study import (
    provenance as base_provenance,
)

PLAN = dict(
    version=1,
    conditioning="Fixed generating/reference cuts; not threshold estimation or SBC.",
    existing="All 6 R references, 12 frozen cases, and 20 earlier scaling cases.",
    heldout="12 prespecified size/shape combinations, with cyclic 2–5 categories, "
    "root settings, missing/zero, rare/absent states and branch units.",
    sizes=[32, 128, 512],
    shapes=["balanced", "asymmetric", "star", "non_ultrametric"],
    seed=[20261217, "size", "shape"],
    selection="No outcome-based filtering or regeneration; exhausted cases remain.",
)
MODES = {
    "quick": dict(
        max_seconds=30.0,
        max_memory_mb=512.0,
        max_points=16384,
        max_evaluations=12,
        max_order=24,
        max_tail_sd=40.0,
    ),
    "confirmation": dict(
        max_seconds=300.0,
        max_memory_mb=2048.0,
        max_points=65536,
        max_evaluations=16,
        max_order=32,
        max_tail_sd=64.0,
    ),
}


def provenance():
    """Hash executable inputs, including this runner, but exclude prose changes."""
    result = base_provenance()
    path = Path(__file__)
    syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
    result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
        syntax.encode()
    ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def cases(suite):
    """Freeze independent streams before observing any held-out results."""
    if suite != "heldout":
        return [dict(c, suite=suite) for c in study_cases(suite, 1024)]
    result = []
    for size_index, n in enumerate(PLAN["sizes"]):
        for shape in range(4):
            result.append(
                dict(
                    generate_case(
                        f"adaptive-heldout/{n}/{shape}",
                        n=n,
                        shape=shape,
                        k=2 + (size_index + shape) % 4,
                        fixed=bool((size_index + shape) % 2),
                        scenario=["prior", "missing_zero", "rare", "absent"][
                            (size_index + shape) % 4
                        ],
                        seed=[20261217, n, shape],
                        units=[0.01, 1.0, 100.0][(2 * size_index + shape) % 3],
                    ),
                    suite="heldout",
                )
            )
    return result


def evaluate_task(task):
    """Persist every fit, exhaustion or exception, with peak process memory."""
    path = Path(task["path"])
    if path.exists():
        record = json.loads(path.read_text())
        if record["identity"] != task["identity"]:
            raise ValueError("Adaptive cache identity mismatch.")
        return dict(id=task["case"]["id"], cached=True, status=record["status"])
    start = time.perf_counter()
    baseline_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    case = task["case"]
    record = dict(
        identity=task["identity"],
        status="exception",
        error=None,
        config=task["config"],
        stable=False,
        result=None,
    )
    try:
        model = ThresholdTreeModel(
            toytree.tree(case["newick"]),
            pd.Series(case["observed"], dtype=float),
            len(case["labels"]),
            state_labels=case["labels"],
            thresholds=case["truth_cuts"],
            priors=case["priors"],
            root_state=case.get("root_fixed"),
        )
        study = adaptive_prune_threshold(model, **task["config"])
        record.update(
            {k: v for k, v in study.items() if k not in ("result", "evaluations")}
        )
        record["evaluations"] = study["evaluations"].to_dict("records")
        fit = study["result"]
        if fit is not None:
            record["result"] = dict(
                log_likelihood=fit.log_likelihood,
                diagnostics=fit.diagnostics,
                nodes=fit.ancestral.index.tolist(),
                probabilities=fit.ancestral.probabilities.tolist(),
                moments=fit.ancestral[["mean", "sd"]].to_numpy(),
            )
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record.update(
        seconds=time.perf_counter() - start,
        baseline_peak_rss_mib=baseline_rss,
        peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    )
    write_json(path, clean(record))
    return dict(
        id=case["id"], cached=False, status=record["status"], seconds=record["seconds"]
    )


def _comparison_passed(row):
    if not row:
        return False
    return all(
        row.get(k) is not None and row[k] <= tolerance
        for k, tolerance in (
            ("loglik_change", 1e-6),
            ("probability_change", 1e-6),
            ("moment_change", 1e-5),
        )
    )


def score_case(case, record):
    """Independently apply saved numerical gates and external reference limits."""
    fit = record.get("result")
    resolved = [r for r in record.get("evaluations", []) if r.get("domain_resolved")]
    passed = bool(
        record.get("stable")
        and record.get("status") == "converged"
        and len(resolved) >= 2
        and _comparison_passed(record.get("domain_change"))
    )
    for row in resolved[-2:]:
        passed &= bool(
            _comparison_passed(row)
            and row.get("max_kernel_mass_error") is not None
            and row["max_kernel_mass_error"] <= 1e-6
            and row.get("max_normalization_residual") is not None
            and row["max_normalization_residual"] <= 1e-10
            and not row.get("evidence_exceeds_one")
        )
    summary = dict(
        id=case["id"],
        suite=case["suite"],
        ntips=case["ntips"],
        shape=case["shape"],
        status=record.get("status", "missing"),
        reason=record.get("reason", record.get("error")),
        accepted=False,
        seconds=record.get("seconds"),
        peak_rss_mib=record.get("peak_rss_mib"),
        attempts=len(record.get("evaluations", [])),
    )
    if fit is not None:
        diagnostics = fit["diagnostics"]
        proxy = diagnostics["log_relative_tail_proxy"]
        no_truncation = (
            case.get("root_fixed") is not None and diagnostics["internal_groups"] == 1
        )
        passed &= bool(no_truncation or proxy is not None and proxy <= np.log(1e-6))
        summary.update(
            log_likelihood=fit["log_likelihood"],
            diagnostics=diagnostics,
            resolution_checks=resolved,
            domain_change=record.get("domain_change"),
        )
        if "reference_probability" in case:
            rows = dict(zip(fit["nodes"], fit["probabilities"]))
            evidence_error = abs(
                np.exp(fit["log_likelihood"]) - case["reference_probability"]
            )
            posterior_error = max(
                abs(rows[n][s] - p) for n, s, p in case["reference_posteriors"]
            )
            summary.update(
                reference_evidence_error=evidence_error,
                reference_posterior_error=posterior_error,
            )
            passed &= evidence_error <= 2e-9 and posterior_error <= 2e-7
        summary["accepted"] = bool(passed)
    return summary


def score_manifest(manifest_path, output):
    """Score saved tasks without refitting, retaining missing or failed cases."""
    manifest = json.loads(Path(manifest_path).read_text())
    rows = []
    for task in manifest["tasks"]:
        path = Path(task["path"])
        if path.exists():
            record = json.loads(path.read_text())
            if record["identity"] != task["identity"]:
                raise ValueError("Adaptive cache identity mismatch during scoring.")
        else:
            record = dict(status="missing", error="missing evaluation")
        rows.append(score_case(task["case"], record))
    suites = sorted({r["suite"] for r in rows})
    summary = {}
    for suite in suites:
        selected = [r for r in rows if r["suite"] == suite]
        summary[suite] = dict(
            cases=len(selected),
            accepted=sum(r["accepted"] for r in selected),
            exhausted=sum(r["status"] == "budget_exhausted" for r in selected),
            missing=sum(r["status"] == "missing" for r in selected),
            exceptions=sum(r["status"] == "exception" for r in selected),
            seconds=sum(r["seconds"] or 0 for r in selected),
            max_peak_rss_mib=max((r["peak_rss_mib"] or 0) for r in selected),
        )
    report = dict(
        version=VERSION,
        plan=PLAN,
        config=manifest["config"],
        provenance={
            k: v for k, v in manifest["provenance"].items() if k != "source_files"
        },
        memory_note="Fresh Linux process per case; peak RSS includes imports/model. "
        "Array-work budgets exclude that overhead and are not RSS limits.",
        summary=summary,
        cases=rows,
    )
    write_json(output, report)
    return report


def main():
    """Run numerical process tasks or rescore the existing scientific manifest."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("evaluate", "score", "all"), default="all")
    parser.add_argument(
        "--suite",
        choices=("references", "development", "scaling", "heldout", "all"),
        default="all",
    )
    parser.add_argument("--mode", choices=tuple(MODES), default="confirmation")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-adaptive"
    )
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.stage != "score":
        if args.workers < 1:
            parser.error("workers must be positive")
        source = provenance()
        suites = (
            ["references", "development", "scaling", "heldout"]
            if args.suite == "all"
            else [args.suite]
        )
        tasks = []
        for suite in suites:
            for case in cases(suite):
                identity = digest(
                    dict(case=case, config=MODES[args.mode], source=source)
                )
                tasks.append(
                    dict(
                        case=case,
                        config=MODES[args.mode],
                        identity=identity,
                        path=str((args.cache / f"{identity}.json").resolve()),
                    )
                )
        write_json(
            args.manifest,
            dict(tasks=tasks, config=MODES[args.mode], provenance=source, plan=PLAN),
        )
        with ProcessPoolExecutor(
            max_workers=args.workers,
            max_tasks_per_child=1,
            mp_context=multiprocessing.get_context("spawn"),
        ) as pool:
            futures = [pool.submit(evaluate_task, t) for t in tasks]
            for count, future in enumerate(as_completed(futures), 1):
                print(count, "/", len(tasks), future.result(), flush=True)
    if args.stage != "evaluate":
        report = score_manifest(args.manifest, args.output)
        print(json.dumps(report["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
