"""Frozen-panel collapsed-kernel and conditional-estimator comparison.

Separate fit/score stages retain complete draw archives, failures and executable
source provenance. This is a development gate, not a calibration cohort. No
confirmation sample is generated unless the frozen development rule passes.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _probability_summary
from validation.pcm_inference.compare_threshold_samplers import (
    clean,
    digest,
    source_provenance,
)
from validation.pcm_inference.research.threshold._threshold_sampler import sample_chains
from validation.pcm_inference.research.threshold.fit import _fit
from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_subtree_study import cases, model_for

HERE = Path(__file__).resolve().parent
SPEC = dict(
    version=1,
    panel="All 12 frozen subtree development cases: "
    "eight difficult cases and four controls.",
    variants=["gibbs", "collapsed"],
    pilot="Two independent chains, 120 sweeps, 20 burnin; CPU timing only.",
    budget="Four chains; approximately 4000 Gibbs sweeps of CPU per fit; "
    "candidate sweeps rounded to 20, bounded 400..16000, burnin 20%, thin 1. "
    "Report actual CPU and wall times; do not assert equal realized budgets.",
    estimator="Score indicator and conditional probability estimators "
    "on identical draws. "
    "Compare MCSE squared times total CPU (fitting plus estimator scoring); "
    "retain undefined precision and analytic constants separately.",
    promotion="All fits complete; geometric mean minimum-coordinate "
    "ESS/CPU ratio >=1.2; "
    "no fewer coordinate passes; conditional-estimator probability efficiency "
    "ratio >=1 with no increase in undefined ancestral MCSE counts. "
    "For each dataset use the geometric mean over positive finite paired "
    "MCSE-squared CPU ratios; then geometric mean across datasets. "
    "Require a defined ratio in every dataset. Otherwise retain Gibbs and "
    "do not launch the larger fresh cohort.",
)


def provenance():
    """Hash executable sources, independent of documentation and formatting."""
    result = source_provenance()
    for path in (Path(__file__), HERE / "threshold_subtree_study.py"):
        code = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
            code.encode()
        ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def make_model(case, variant):
    """Use identical scientific targets, with a private kernel override only."""
    _, _, model = model_for(case, "single")
    if variant == "collapsed":
        model._collapsed_terminal = True
    return model


def pilot(case):
    """Allocate effort from independent timings, without viewing inference results."""
    times = {}
    for variant in SPEC["variants"]:
        model = make_model(case, variant)
        start = time.process_time()
        result = sample_chains(
            model,
            nchains=2,
            nsteps=120,
            burnin=20,
            seed=int(digest([98121, case["id"], variant])[:16], 16),
        )
        times[variant] = time.process_time() - start
        if any(row["error"] for row in result["chain_diagnostics"]):
            raise RuntimeError(
                f"Pilot failed for {case['id']}: {result['chain_diagnostics']}"
            )
    return times


def read_record(task):
    """Reject changed task configurations or corrupted cached draws."""
    path = Path(task["path"])
    row = json.loads(path.read_text())
    if row["task"] != task:
        raise ValueError("Cached task configuration differs.")
    if (
        hashlib.sha256(path.with_suffix(".npz").read_bytes()).hexdigest()
        != row["draw_sha256"]
    ):
        raise ValueError("Cached draw checksum mismatch.")
    return row


def fit_task(task):
    """Cache each fit atomically; score stage reuses these draws without sampling."""
    path = Path(task["path"])
    if path.exists():
        return read_record(task)["complete"]
    if provenance()["source_sha256"] != task["provenance"]["source_sha256"]:
        raise ValueError("Source changed: score saved fits or use a fresh cache.")
    model = make_model(task["case"], task["variant"])
    cpu, wall = time.process_time(), time.perf_counter()
    fit = _fit(model, seed=task["seed"], **task["controls"])
    cpu, wall = time.process_time() - cpu, time.perf_counter() - wall
    active = fit.diagnostics.loc[~fit.diagnostics.fixed]
    row = dict(
        task=task,
        complete=fit.complete,
        converged=fit.converged,
        cpu_seconds=cpu,
        wall_seconds=wall,
        max_rhat=active.rhat.max(),
        min_bulk_ess=active.ess_bulk.min(),
        min_tail_ess=active.ess_tail.min(),
        parameters=fit.parameter_summary.to_dict("index"),
        chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
        execution_provenance=fit.execution_provenance,
    )
    temp = path.with_suffix(".tmp")
    with temp.open("wb") as stream:
        np.savez_compressed(
            stream,
            liabilities=fit.group_liability_draws,
            thresholds=fit.threshold_draws,
            node_groups=fit.node_groups,
        )
    temp.replace(path.with_suffix(".npz"))
    row["draw_sha256"] = hashlib.sha256(
        path.with_suffix(".npz").read_bytes()
    ).hexdigest()
    temp.write_text(json.dumps(clean(row), sort_keys=True, allow_nan=False))
    temp.replace(path)
    return fit.complete


def score_task(task):
    """Audit every saved state and compute both estimators on the stored chains."""
    row = read_record(task)
    if not row["complete"]:
        return row
    model = make_model(task["case"], task["variant"])
    with np.load(Path(task["path"]).with_suffix(".npz"), allow_pickle=False) as data:
        liabilities, thresholds = data["liabilities"], data["thresholds"]
        np.testing.assert_array_equal(data["node_groups"], model.node_groups)
    if not np.isfinite(liabilities).all() or not np.isfinite(thresholds).all():
        raise ValueError("Complete archive contains nonfinite draws.")
    assert np.all(thresholds[..., 0] == 0) and np.all(np.diff(thresholds, axis=-1) > 0)
    checked = 0
    for group, observed in enumerate(model.observed):
        if observed >= 0:
            state = (liabilities[..., group, None] >= thresholds).sum(axis=-1)
            if np.any(state != observed):
                raise ValueError("Archive violates observation constraints.")
            checked += state.size
    if model.root_fixed is not None:
        np.testing.assert_array_equal(liabilities[..., model.root], model.root_fixed)
    groups = sorted(set(model.node_groups[model.tree.ntips :]) | {model.root})
    fit = SimpleNamespace(group_liability_draws=liabilities, threshold_draws=thresholds)
    row["estimators"] = {}
    for method in ("indicator", "conditional"):
        start = time.process_time()
        _, _, records = _probability_summary(model, fit, method)
        elapsed = time.process_time() - start
        selected = [
            dict(group=g, state=s, **records[(g, s)])
            for g in groups
            for s in model.labels
        ]
        active = [r for r in selected if not r["fixed"]]
        row["estimators"][method] = dict(
            cpu_seconds=elapsed,
            undefined=sum(not np.isfinite(r["mcse_mean"]) for r in active),
            failed=sum(r["status"] != "passed" for r in active),
            fixed=sum(r["fixed"] for r in selected),
            records=selected,
        )
    row["observation_checks"] = checked
    return clean(row)


def geometric(values):
    """Return a ratio only for nonempty finite positive comparisons."""
    return (
        float(np.exp(np.log(values).mean()))
        if values and all(x is not None and np.isfinite(x) and x > 0 for x in values)
        else None
    )


def probability_ratio(a, ma, b, mb):
    """Precision efficiency of b relative to a, including estimator CPU overhead."""
    if "estimators" not in a or "estimators" not in b:
        return dict(ratio=None, defined=0, total=0)
    ea, eb = a["estimators"][ma], b["estimators"][mb]
    ta, tb = a["cpu_seconds"] + ea["cpu_seconds"], b["cpu_seconds"] + eb["cpu_seconds"]
    ratios = []
    for x, y in zip(ea["records"], eb["records"]):
        if (x["group"], x["state"]) != (y["group"], y["state"]):
            raise ValueError("Probability state order differs.")
        if not x["fixed"] and not y["fixed"] and x["mcse_mean"] and y["mcse_mean"]:
            ratios.append((x["mcse_mean"] ** 2 * ta) / (y["mcse_mean"] ** 2 * tb))
    return dict(ratio=geometric(ratios), defined=len(ratios), total=len(ea["records"]))


def summarize(rows):
    """Retain failures and make the frozen development decision explicit."""
    pairs = []
    for identity in dict.fromkeys(r["task"]["case"]["id"] for r in rows):
        a, b = [
            next(
                r
                for r in rows
                if r["task"]["case"]["id"] == identity and r["task"]["variant"] == v
            )
            for v in SPEC["variants"]
        ]
        coordinate = (
            (b["min_bulk_ess"] / b["cpu_seconds"])
            / (a["min_bulk_ess"] / a["cpu_seconds"])
            if a["min_bulk_ess"] and b["min_bulk_ess"]
            else None
        )
        pairs.append(
            dict(
                case=identity,
                coordinate_efficiency=coordinate,
                collapsed_probability_efficiency=probability_ratio(
                    a, "conditional", b, "conditional"
                ),
                gibbs_conditional_vs_indicator=probability_ratio(
                    a, "indicator", a, "conditional"
                ),
                collapsed_conditional_vs_indicator=probability_ratio(
                    b, "indicator", b, "conditional"
                ),
            )
        )
    counts = {
        v: dict(
            complete=sum(r["complete"] for r in rows if r["task"]["variant"] == v),
            converged=sum(r["converged"] for r in rows if r["task"]["variant"] == v),
            undefined=sum(
                r.get("estimators", {}).get("conditional", {}).get("undefined", 0)
                for r in rows
                if r["task"]["variant"] == v
            ),
        )
        for v in SPEC["variants"]
    }
    coordinate = geometric([p["coordinate_efficiency"] for p in pairs])
    probability = geometric(
        [p["collapsed_probability_efficiency"]["ratio"] for p in pairs]
    )
    promising = (
        all(r["complete"] for r in rows)
        and coordinate is not None
        and coordinate >= 1.2
        and probability is not None
        and probability >= 1
        and counts["collapsed"]["converged"] >= counts["gibbs"]["converged"]
        and counts["collapsed"]["undefined"] <= counts["gibbs"]["undefined"]
    )
    return dict(
        spec=SPEC,
        counts=counts,
        coordinate_efficiency=coordinate,
        probability_efficiency=probability,
        qualifies_for_fresh_cohort=promising,
        pairs=pairs,
        fits=[
            {k: v for k, v in r.items() if k not in ("task", "estimators")}
            | dict(
                case=r["task"]["case"]["id"],
                variant=r["task"]["variant"],
                estimator_diagnostics={
                    m: {k: v for k, v in e.items() if k != "records"}
                    for m, e in r.get("estimators", {}).items()
                },
            )
            for r in rows
        ],
    )


def main():
    """Run tasks in independent processes or score saved results without refitting."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["fit", "score", "all"], default="all")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-collapsed"
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=HERE / "results-threshold-collapsed-development.json",
    )
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    manifest = args.cache / "manifest.json"
    with multiprocessing.get_context("spawn").Pool(args.jobs) as pool:
        if not manifest.exists():
            if args.stage == "score":
                raise ValueError("Score requires a saved manifest.")
            panel = cases("development")
            timings = pool.map(pilot, panel)
            source = provenance()
            tasks = []
            for case, timing in zip(panel, timings):
                for variant in SPEC["variants"]:
                    nsteps = (
                        4000
                        if variant == "gibbs"
                        else int(
                            np.clip(
                                round(4000 * timing["gibbs"] / timing[variant] / 20)
                                * 20,
                                400,
                                16000,
                            )
                        )
                    )
                    task = dict(
                        case=case,
                        variant=variant,
                        pilot_cpu=timing,
                        provenance=source,
                        controls=dict(
                            nchains=4, nsteps=nsteps, burnin=nsteps // 5, thin=1
                        ),
                        seed=int(digest([98122, case["id"], variant])[:16], 16),
                    )
                    task["path"] = str(args.cache.resolve() / (digest(task) + ".json"))
                    tasks.append(task)
            manifest.write_text(
                json.dumps(dict(spec=SPEC, tasks=tasks), sort_keys=True)
            )
        saved = json.loads(manifest.read_text())
        if saved["spec"] != SPEC:
            raise ValueError("Study specification differs from the frozen manifest.")
        tasks = saved["tasks"]
        if args.stage != "score":
            for index, complete in enumerate(pool.imap_unordered(fit_task, tasks), 1):
                print(
                    f"{index}/{len(tasks)} fits finished; complete={complete}",
                    flush=True,
                )
        if args.stage != "fit":
            rows = pool.map(score_task, tasks)
            report = summarize(rows)
            report["manifest_sha256"] = hashlib.sha256(
                manifest.read_bytes()
            ).hexdigest()
            report["fit_source_sha256"] = tasks[0]["provenance"]["source_sha256"]
            report["score_source_sha256"] = provenance()["source_sha256"]
            args.output.write_text(
                json.dumps(clean(report), indent=2, sort_keys=True, allow_nan=False)
                + "\n"
            )
            (args.cache / "scores.json").write_text(
                json.dumps(clean(rows), sort_keys=True, allow_nan=False)
            )
            print(
                json.dumps(
                    {
                        k: v
                        for k, v in report.items()
                        if k not in ("pairs", "fits", "spec")
                    },
                    indent=2,
                )
            )


if __name__ == "__main__":
    main()
