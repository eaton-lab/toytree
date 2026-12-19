"""Compare OU mean-only interweaving with added attraction/liability updates.

The baseline disables just the new move inside an isolated fit task. Both arms
use the same probability-mean diagnostics, source, priors and dataset streams.
This validation-only ablation is not a public sampler option. Fit and score are
separate; independent-panel seeds are fixed before examining results.
"""

import argparse
import ast
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_ou_joint_study import diagnostics, fit_task
from validation.pcm_inference.threshold_ou_study import (
    ROOT,
    build_tasks,
    provenance,
    write_json,
)

VERSION = "ou-alpha-study-v1"
PANELS = {
    "development": (0, 1, 2, 3, 4, 5, 98, 103),
    "independent": (6, 7, 8, 9, 10, 11, 99, 102),
}
VARIANTS = ("means_only", "means_and_alpha")


def source_record():
    """Include the comparison driver and reused task writer in source identity."""
    result = provenance()
    for path in [
        Path(__file__),
        Path(__file__).with_name("threshold_ou_joint_study.py"),
    ]:
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["files"][str(path.relative_to(ROOT))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    result["sha256"] = hashlib.sha256(
        json.dumps(
            {"files": result["files"], "environment": result["environment"]},
            sort_keys=True,
        ).encode()
    ).hexdigest()
    return result


def tasks_for(cache, source, mode, panel):
    """Declare matched tasks; the independent panel uses a new seed family."""
    parents = build_tasks(
        argparse.Namespace(mode="confirmation", model="all", cache=cache), source
    )
    result = []
    for parent in parents:
        if (
            parent["replicate"] not in PANELS[panel]
            or parent.get("sensitivity")
            or parent["category"] == "scaling"
        ):
            continue
        parent = dict(parent)
        if panel == "independent":
            streams = np.random.SeedSequence(
                [739021, parent["replicate"], int(parent["model"] == "regime")]
            ).spawn(2)
            parent["generation_seed"], parent["fitting_seed"] = [
                int(s.generate_state(1)[0]) for s in streams
            ]
        for variant in VARIANTS:
            identifier = f"{parent['id']}-{variant}"
            result.append(
                dict(
                    parent,
                    dataset=parent["id"],
                    id=identifier,
                    sampler="blocked",
                    variant=variant,
                    panel=panel,
                    alpha_study_version=VERSION,
                    path=str(cache / f"{identifier}.json"),
                    nsteps=20000 if mode == "confirmation" else 3000,
                    burnin=5000 if mode == "confirmation" else 750,
                )
            )
    return result


def _omit_alpha(*args, **kwargs):
    """Validation-only ablation: consume no randomness and leave the state intact."""


def run_task(task):
    """Restore the ordinary kernel even after a failed baseline fit."""
    from toytree.pcm.src.threshold import _threshold_ou_sampler as kernel

    original = kernel.update_joint_alpha
    try:
        if task["variant"] == "means_only":
            kernel.update_joint_alpha = _omit_alpha
        return fit_task(task)
    finally:
        kernel.update_joint_alpha = original


def score(manifest, cache, output):
    """Compare archived outcomes, without fitting or selecting successful tasks."""
    pairs, missing = {}, []
    for task in manifest["tasks"]:
        path = cache / Path(task["path"]).name
        if not path.exists():
            missing.append(task["id"])
            continue
        record = json.loads(path.read_text())
        if record["task"] != task:
            raise ValueError(f"Changed cached configuration: {path}")
        summary = diagnostics(record)
        alpha = next(
            (r for r in record.get("summary", []) if r["quantity"] == "log_alpha"), {}
        )
        summary["log_alpha_bulk_ess"] = alpha.get("ess_bulk")
        summary["log_alpha_rhat"] = alpha.get("rhat")
        checks = [
            r for r in record.get("probability_diagnostics", []) if not r["fixed"]
        ]
        summary["probability_checks"] = len(checks)
        summary["probability_status_counts"] = {
            s: sum(r["status"] == s for r in checks)
            for s in sorted({r["status"] for r in checks})
        }
        summary["alpha_joint_counters"] = [
            {k: v for k, v in r.items() if k.startswith("alpha_joint_")}
            for r in record.get("chain_diagnostics", [])
        ]
        summary["intervals"] = [
            dict(
                quantity=r["quantity"],
                truth=record["truth"][r["quantity"]],
                lower=r["lower"],
                upper=r["upper"],
                covered=r["lower"] <= record["truth"][r["quantity"]] <= r["upper"],
            )
            for r in record.get("summary", [])
            if r["quantity"] in record.get("truth", {}) and not r["fixed"]
        ]
        pairs.setdefault(task["dataset"], {})[task["variant"]] = summary
    ratios = []
    for pair in pairs.values():
        if all(v in pair for v in VARIANTS):
            old, new = [pair[v] for v in VARIANTS]
            a, b = [r["minimum_bulk_ess_per_cpu_second"] for r in [old, new]]
            pair["minimum_ess_per_cpu_second_ratio"] = b / a if a and b else None
            if a and b:
                ratios.append(b / a)
    totals = {}
    for variant in VARIANTS:
        rows = [p[variant] for p in pairs.values() if variant in p]
        totals[variant] = dict(
            tasks=len(rows),
            complete=sum(r["complete"] for r in rows),
            coordinate_passes=sum(r["converged"] for r in rows),
            probability_passes=sum(r["probabilities_passed"] for r in rows),
            probability_checks=sum(r["probability_checks"] for r in rows),
            probability_check_failures=sum(
                r["probability_check_failures"] for r in rows
            ),
        )
    report = dict(
        version=VERSION,
        panel=manifest["panel"],
        mode=manifest["mode"],
        source=manifest["source"],
        selection=list(PANELS[manifest["panel"]]),
        totals=totals,
        missing=missing,
        pairs=pairs,
        median_minimum_ess_per_cpu_second_ratio=float(np.median(ratios))
        if ratios
        else None,
    )
    write_json(output, report)
    print(json.dumps(totals, indent=2), flush=True)


def main():
    """Run tasks or score the saved manifest without changing its configuration."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["fit", "score"], required=True)
    parser.add_argument(
        "--mode", choices=["quick", "confirmation"], default="confirmation"
    )
    parser.add_argument("--panel", choices=list(PANELS), default="development")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    cache = args.cache.resolve()
    manifest_path = cache / "manifest.json"
    if args.stage == "score":
        if args.output is None:
            parser.error("--output is required for score")
        score(json.loads(manifest_path.read_text()), cache, args.output)
        return
    source = source_record()
    manifest = dict(
        version=VERSION,
        panel=args.panel,
        mode=args.mode,
        source=source,
        tasks=tasks_for(cache, source, args.mode, args.panel),
    )
    if manifest_path.exists() and json.loads(manifest_path.read_text()) != manifest:
        raise ValueError("Manifest differs; use a fresh cache.")
    write_json(manifest_path, manifest)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for future in as_completed(
            [pool.submit(run_task, t) for t in manifest["tasks"]]
        ):
            print(*future.result(), flush=True)


if __name__ == "__main__":
    main()
