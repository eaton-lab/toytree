"""Audit fixed-cut likelihoods and proposal ratios as ordered gaps change.

Each task saves one numerical evaluation and an independent scalar reference.
Scoring only reads those records; it never refits. No threshold sampler or
public inference API is introduced by this development study.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.compare_threshold_samplers import clean, digest
from validation.pcm_inference.research.threshold._threshold_adaptive import (
    adaptive_prune_threshold,
)
from validation.pcm_inference.run_validation import StripDocstrings, write_json
from validation.pcm_inference.threshold_adaptive_study import (
    provenance as base_provenance,
)
from validation.pcm_inference.threshold_cutpoint_reference import case_target

HERE = Path(__file__).resolve().parent
PLAN = dict(
    version=1,
    target=(
        "Fixed-cut likelihood and adjacent log-gap proposal ratios; no "
        "threshold estimation."
    ),
    gaps=(
        "21 logarithmically spaced gaps from 1e-14 to 16; local triplets "
        "around .2, .8, 2 and 8, with log steps +/-1e-5."
    ),
    cases=(
        "Seven designed cases and four independently seeded held-out "
        "cases; every case retained."
    ),
    conditioning=(
        "First cut zero, diffusion one, proper Normal or fixed root. In "
        "four-state examples the final gap moves above a fixed cut of .8."
    ),
    reference=(
        "Independent scalar Gaussian integration, including analytically "
        "marginalized stems in non-star cases."
    ),
    tolerances=dict(
        loglik=1e-6, log_ratio=2e-6, acceptance=2e-6, reference_relative=1e-8
    ),
    inference_limit=(
        "Acceptance checks include a stated Normal log-gap prior, but run "
        "no Markov chain and establish no posterior calibration or "
        "gradient accuracy."
    ),
)
MODES = dict(
    quick=dict(max_seconds=10.0, max_points=16384, max_memory_mb=256.0),
    confirmation=dict(max_seconds=30.0, max_points=32768, max_memory_mb=512.0),
)


def provenance():
    """Include reference and design code while excluding prose from identities."""
    result = base_provenance()
    for path in (Path(__file__), HERE / "threshold_cutpoint_reference.py"):
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def cases():
    """Specify cases before fitting, with no outcome-dependent regeneration."""
    base = dict(
        times=[0.2, 0.7, 1.4],
        states=[0, 1, 2],
        root_mean=0.3,
        root_sd=1.2,
        root_fixed=None,
        stem=0.0,
        units=1.0,
        nstates=3,
        cohort="designed",
    )
    result = [
        dict(base, id="star"),
        dict(base, id="clade", stem=0.4),
        dict(base, id="fixed_clade", stem=0.4, root_fixed=0.2),
        dict(base, id="rare_fixed_star", root_fixed=0.1, states=[2, 2, 1]),
        dict(base, id="zero_observation", times=[0.0, 0.7, 1.4], states=[1, 1, 2]),
        dict(
            base,
            id="four_state_clade",
            stem=0.35,
            nstates=4,
            times=[0.2, 0.7, 1.4, 0.8],
            states=[0, 1, 2, 3],
        ),
        dict(
            base,
            id="absent_middle_state",
            nstates=4,
            times=[0.2, 0.7, 1.4, 0.8],
            states=[0, 1, -1, 3],
        ),
    ]
    for index in range(4):
        rng = np.random.default_rng(np.random.SeedSequence([20261002, index]))
        k = 3 + index % 2
        result.append(
            dict(
                base,
                id=f"heldout_{index}",
                cohort="heldout",
                nstates=k,
                times=rng.uniform(0.15, 1.6, k).tolist(),
                states=list(range(k)),
                root_mean=float(rng.uniform(-0.4, 0.4)),
                root_sd=float(rng.uniform(0.7, 1.5)),
                stem=0.6 if index % 2 else 0.0,
                units=[0.01, 1.0, 100.0, 1.0][index],
            )
        )
    # Rescale all quantities coherently. The sweep itself is in dimensionless
    # gap units and is multiplied by sqrt(branch units) when constructing cuts.
    for case in result:
        u, s = case["units"], np.sqrt(case["units"])
        case["times"] = [t * u for t in case["times"]]
        case["stem"] *= u
        case["root_mean"] *= s
        case["root_sd"] *= s
        if case["root_fixed"] is not None:
            case["root_fixed"] *= s
    return result


def gap_values(mode):
    """Specify a global sweep and small proposals across changing panel grids."""
    if mode == "quick":
        return [1e-14, 1e-8, 0.2 * np.exp(-1e-5), 0.2, 0.2 * np.exp(1e-5), 2.0, 16.0]
    values = list(np.geomspace(1e-14, 16.0, 21))
    values += [
        center * np.exp(step)
        for center in (0.2, 0.8, 2.0, 8.0)
        for step in (-1e-5, 0.0, 1e-5)
    ]
    return sorted(set(map(float, values)))


def make_inputs(case, gap):
    """Build production inputs separately from the explicit scalar reference."""
    names = [f"t{i}" for i in range(len(case["times"]))]
    tips = ",".join(
        f"{name}:{duration:.17g}" for name, duration in zip(names, case["times"])
    )
    newick = f"({tips});"
    if case["stem"]:
        newick = f"(({tips}):{case['stem']:.17g},missing:{case['units']:.17g});"
    scale = np.sqrt(case["units"])
    cuts = (
        [0.0, gap * scale]
        if case["nstates"] == 3
        else [0.0, 0.8 * scale, (0.8 + gap) * scale]
    )
    data = pd.Series(
        {
            name: np.nan if state < 0 else state
            for name, state in zip(names, case["states"])
        }
    )
    return newick, data, cuts


def evaluate_task(task):
    """Cache the numerical attempt and independent target without hiding errors."""
    path = Path(task["path"])
    if path.exists():
        record = json.loads(path.read_text())
        if record["identity"] != task["identity"]:
            raise ValueError("Cutpoint cache identity mismatch.")
        return dict(id=task["id"], cached=True)
    start = time.perf_counter()
    row = dict(
        identity=task["identity"],
        id=task["id"],
        case=task["case"]["id"],
        gap=task["gap"],
        status="exception",
        error=None,
        stable=False,
        reference=None,
        fit=None,
    )
    try:
        case = task["case"]
        newick, data, cuts = make_inputs(case, task["gap"])
        row["cuts"] = cuts
        row["reference"] = case_target(case, cuts)
        model = ThresholdTreeModel(
            toytree.tree(newick),
            data,
            case["nstates"],
            thresholds=cuts,
            root_state=case["root_fixed"],
            priors=dict(root_mean=case["root_mean"], root_sd=case["root_sd"]),
        )
        study = adaptive_prune_threshold(model, **task["config"])
        row.update(
            status=study["status"],
            stable=study["stable"],
            reason=study["reason"],
            evaluations=study["evaluations"].to_dict("records"),
            domain_change=study["domain_change"],
        )
        if study["result"] is not None:
            fit = study["result"]
            row["fit"] = dict(
                log_likelihood=fit.log_likelihood, diagnostics=fit.diagnostics
            )
    except Exception as exc:
        row["error"] = f"{type(exc).__name__}: {exc}"
    row["seconds"] = time.perf_counter() - start
    write_json(path, clean(row))
    return dict(
        id=task["id"], status=row["status"], seconds=row["seconds"], cached=False
    )


def score_record(record):
    """Recheck saved convergence gates and independent likelihood accuracy."""
    from validation.pcm_inference.threshold_adaptive_study import _comparison_passed

    fit, reference = record.get("fit"), record.get("reference")
    error = None
    passed = bool(
        record.get("stable")
        and record.get("status") == "converged"
        and fit
        and reference
    )
    resolved = [r for r in record.get("evaluations", []) if r.get("domain_resolved")]
    passed &= len(resolved) >= 2 and _comparison_passed(record.get("domain_change"))
    for r in resolved[-2:]:
        passed &= bool(
            _comparison_passed(r)
            and r.get("max_kernel_mass_error") is not None
            and r["max_kernel_mass_error"] <= 1e-6
            and r.get("max_normalization_residual") is not None
            and r["max_normalization_residual"] <= 1e-10
            and not r.get("evidence_exceeds_one")
        )
    if fit and reference:
        error = abs(fit["log_likelihood"] - reference["log_likelihood"])
        d = fit["diagnostics"]
        proxy = d["log_relative_tail_proxy"]
        # JSON null represents the exact -inf bound when no coordinate or
        # internal transition was truncated (fixed-root stars).
        no_tail = (
            d["internal_groups"] == 1
            and d["grid_points"] == 1
            and d["log_combined_tail_bound"] is None
        )
        passed &= bool(
            (no_tail or proxy is not None and proxy <= np.log(1e-6))
            and error <= PLAN["tolerances"]["loglik"]
            and reference["relative_error"] <= PLAN["tolerances"]["reference_relative"]
        )
    else:
        passed = False
    return bool(passed), error


def score_manifest(manifest_path, output):
    """Score saved points and proposal ratios without any numerical evaluations."""
    manifest = json.loads(Path(manifest_path).read_text())
    points, groups = [], {}
    for task in manifest["tasks"]:
        path = Path(task["path"])
        row = json.loads(path.read_text()) if path.exists() else dict(status="missing")
        if path.exists() and row["identity"] != task["identity"]:
            raise ValueError("Cutpoint cache identity mismatch during scoring.")
        passed, error = score_record(row)
        point = dict(
            id=task["id"],
            case=task["case"]["id"],
            cohort=task["case"]["cohort"],
            gap=task["gap"],
            passed=passed,
            loglik_error=error,
            status=row["status"],
            reason=row.get("reason", row.get("error")),
            seconds=row.get("seconds"),
            log_likelihood=(row.get("fit") or {}).get("log_likelihood"),
            reference=(row.get("reference") or {}).get("log_likelihood"),
            reference_relative_error=(row.get("reference") or {}).get("relative_error"),
            grid_signature=None,
        )
        if row.get("fit"):
            d = row["fit"]["diagnostics"]
            point["grid_signature"] = [d["order"], d["tail_sd"], d["grid_points"]]
        points.append(point)
        groups.setdefault(point["case"], []).append(point)
    pairs = []
    for case, rows in groups.items():
        rows.sort(key=lambda r: r["gap"])
        for a, b in zip(rows[:-1], rows[1:]):
            pair = dict(
                case=case,
                first=a["id"],
                second=b["id"],
                passed=False,
                log_step=float(np.log(b["gap"] / a["gap"])),
                grid_changed=a["grid_signature"] != b["grid_signature"],
            )
            if all(
                v is not None
                for r in (a, b)
                for v in (r["log_likelihood"], r["reference"])
            ):
                delta = b["log_likelihood"] - a["log_likelihood"]
                target = b["reference"] - a["reference"]
                # Symmetric proposals in log gap with Normal(-.5, .8) prior.
                # This illustrative prior contributes equally to both targets;
                # no Jacobian is needed when both density/proposal use log gap.
                prior = -0.5 * (
                    ((np.log(b["gap"]) + 0.5) / 0.8) ** 2
                    - ((np.log(a["gap"]) + 0.5) / 0.8) ** 2
                )
                errors = [
                    abs(
                        np.exp(min(0.0, sign * (delta + prior)))
                        - np.exp(min(0.0, sign * (target + prior)))
                    )
                    for sign in (-1, 1)
                ]
                pair.update(
                    log_ratio_error=abs(delta - target),
                    acceptance_error=max(errors),
                    reference_log_ratio=target,
                    passed=a["passed"]
                    and b["passed"]
                    and abs(delta - target) <= 2e-6
                    and max(errors) <= 2e-6,
                )
            pairs.append(pair)
    summary = dict(
        points=len(points),
        passed_points=sum(p["passed"] for p in points),
        pairs=len(pairs),
        passed_pairs=sum(p["passed"] for p in pairs),
        grid_changes=sum(p["grid_changed"] for p in pairs),
        missing=sum(p["status"] == "missing" for p in points),
        exhausted=sum(p["status"] == "budget_exhausted" for p in points),
        max_loglik_error=max((p["loglik_error"] or 0.0 for p in points), default=0.0),
        max_log_ratio_error=max(
            (p.get("log_ratio_error", 0.0) for p in pairs), default=0.0
        ),
        max_acceptance_error=max(
            (p.get("acceptance_error", 0.0) for p in pairs), default=0.0
        ),
        seconds=sum(p["seconds"] or 0.0 for p in points),
    )
    report = dict(
        plan=manifest["plan"],
        config=manifest["config"],
        provenance={
            k: v for k, v in manifest["provenance"].items() if k != "source_files"
        },
        summary=summary,
        points=points,
        pairs=pairs,
    )
    report = clean(report)
    write_json(Path(output), report)
    return report


def main():
    """Run frozen process tasks, or score existing results without refitting."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("evaluate", "score", "all"), default="all")
    parser.add_argument("--mode", choices=tuple(MODES), default="confirmation")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-cutpoints"
    )
    args = parser.parse_args()
    if args.stage != "score":
        if args.workers < 1:
            parser.error("workers must be positive")
        source, tasks = provenance(), []
        for case in cases():
            for index, gap in enumerate(gap_values(args.mode)):
                identity = digest(
                    dict(case=case, gap=gap, config=MODES[args.mode], source=source)
                )
                tasks.append(
                    dict(
                        id=f"{case['id']}/{index}",
                        case=case,
                        gap=gap,
                        config=MODES[args.mode],
                        identity=identity,
                        path=str((args.cache / f"{identity}.json").resolve()),
                    )
                )
        write_json(
            args.manifest,
            dict(plan=PLAN, tasks=tasks, provenance=source, config=MODES[args.mode]),
        )
        with ProcessPoolExecutor(
            max_workers=args.workers, mp_context=multiprocessing.get_context("spawn")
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
