"""Fixed-panel subtree experiments with pilot-matched CPU budgets and saved draws.

Fit and score are separate. Pilot timings determine sweep counts before any
candidate inference outcomes are examined. All complete fits, including failed
mixing checks, enter comparisons. This is sampler development, not proof of
calibration on every tree. Confirmation streams are independent of development.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.compare_threshold_samplers import clean, digest
from validation.pcm_inference.research.threshold._threshold_sampler import sample_chains
from validation.pcm_inference.research.threshold.fit import _fit
from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_move_study import (
    HERE,
    generate_case,
    provenance,
    read_records,
    score,
)

PANEL = (169, 167, 221, 189, 253, 161, 128, 225, 0, 31, 199, 207)
SCHEDULES = ("single", "uniform4", "size_balanced")
SPEC = dict(
    version=1,
    panel=list(PANEL),
    panel_selection=(
        "Eight difficult 64-tip cases plus four smaller/star controls from "
        "the completed study; not a random cohort."
    ),
    schedules=list(SCHEDULES),
    pilot=(
        "Four chains, 500 sweeps each, independent pilot seeds; CPU time, no "
        "posterior-based tuning."
    ),
    budget=(
        "Development CPU budget approximates 4000 reference sweeps; "
        "confirmation 8000. Candidate sweep count from paired pilot ratio, "
        "rounded to 20, bounded 1000..32000. Burnin 20%, thin=1. Report "
        "realized CPU and wall time ratios."
    ),
    selection=(
        "Largest geometric mean minimum-coordinate bulk ESS per CPU second "
        "versus single. All fits must complete with defined positive minima. "
        "Promote only if ratio >=1.2, no fewer coordinate passes, and "
        "ancestral ESS/CPU geometric mean >=1 with no increase in undefined "
        "probability MCSE count. Otherwise retain single."
    ),
    confirmation=(
        "32 fresh datasets at 64/128 tips, four shapes, 2..5 categories, "
        "fixed/free roots, prior/missing-zero/rare/absent observations. "
        "Deterministic design and independent streams; retain all outcomes."
    ),
)


def study_source_hash():
    """Hash executable study syntax, excluding formatting and docstrings."""
    syntax = ast.dump(StripDocstrings().visit(ast.parse(Path(__file__).read_text())))
    return hashlib.sha256(syntax.encode()).hexdigest()


def cases(phase):
    """Retain frozen observed development cases; generate confirmation only later."""
    if phase == "development":
        return json.loads((HERE / "fixtures/threshold_subtree_cases.json").read_text())
    result = []
    for i in range(32):
        result.append(
            generate_case(
                f"subtree-confirmation/{i:02d}",
                n=(64, 128)[i // 16],
                shape=i % 4,
                k=2 + (i // 4) % 4,
                fixed=bool((i // 2 + i // 16) % 2),
                scenario=("prior", "missing_zero", "rare", "absent")[(i + i // 4) % 4],
                seed=[20261201, i],
                units=(0.01, 1.0, 100.0)[i % 3],
            )
        )
    return result


def model_for(case, schedule):
    """Create the same scientific target for every fixed schedule."""
    tree = toytree.tree(case["newick"])
    data = pd.Series(case["observed"], name="X", dtype=float)
    model = ThresholdTreeModel(
        tree,
        data,
        len(case["labels"]),
        root_state=case["root_fixed"],
        priors=case["priors"],
    )
    if schedule != "single":
        model._subtree_schedule = schedule
    return tree, data, model


def pilot(case):
    """Time all kernels within one process, with no summaries or outcome selection."""
    timings = {}
    for schedule in SCHEDULES:
        _, _, model = model_for(case, schedule)
        start = time.process_time()
        sampled = sample_chains(
            model,
            nchains=4,
            nsteps=500,
            burnin=100,
            seed=int(digest([20261202, case["id"], schedule])[:16], 16),
        )
        if any(row["error"] for row in sampled["chain_diagnostics"]):
            raise ValueError("Pilot sampling failure; inspect before continuing.")
        timings[schedule] = time.process_time() - start
    return case["id"], timings


def diagnostic_groups(fit, model):
    """Identify slow roots, gaps, tip liabilities, and internal liabilities."""
    groups = {}
    tip_groups = set(model.node_groups[: model.tree.ntips])
    for name, row in fit.summary.iterrows():
        if row.fixed:
            continue
        kind = (
            "root"
            if name == "root_liability"
            else "log_gap"
            if name.startswith("log_gap")
            else "cut"
            if name.startswith("threshold")
            else "tip"
            if int(name[10:-1]) in tip_groups
            else "internal"
        )
        groups.setdefault(kind, []).append(dict(quantity=name, **row.to_dict()))
    return {
        kind: dict(
            count=len(rows),
            failed=sum(r["status"] != "passed" for r in rows),
            min_bulk_ess=min(r["ess_bulk"] for r in rows),
            slowest=sorted(rows, key=lambda r: r["ess_bulk"])[:3],
        )
        for kind, rows in groups.items()
    }


def fit_task(task):
    """Cache complete task draws with summaries that the independent audit reads."""
    path = Path(task["path"])
    if path.exists():
        saved = read_records([task])[0]
        if (
            hashlib.sha256(path.with_suffix(".npz").read_bytes()).hexdigest()
            != saved["draw_sha256"]
        ):
            raise ValueError("Cached draw checksum mismatch")
        return task["case"]["id"], task["variant"], "cached"
    current = provenance()
    if (
        current["source_sha256"] != task["provenance"]["source_sha256"]
        or task["provenance"].get("subtree_study_ast_sha256") != study_source_hash()
    ):
        raise ValueError(
            "Numerical source changed since this manifest was created. "
            "Use --stage score for saved fits, or --cache with a fresh directory."
        )
    case = task["case"]
    tree, data, model = model_for(case, task["subtree_schedule"])
    start, cpu_start = time.perf_counter(), time.process_time()
    fit = _fit(model, seed=task["seed"], **task["controls"])
    cpu = time.process_time() - cpu_start
    wall = time.perf_counter() - start
    active = fit.diagnostics.loc[~fit.diagnostics.fixed]
    row = dict(
        key=task["key"],
        task=task,
        complete=fit.complete,
        converged=fit.converged,
        seconds=cpu,
        wall_seconds=wall,
        timing_unit="process CPU seconds",
        worker_peak_rss_mib=None,
        observation_counts=[
            case["observed"].count(i) for i in range(len(case["labels"]))
        ],
        execution_provenance=fit.execution_provenance,
        max_rhat=active.rhat.max(),
        min_bulk_ess=active.ess_bulk.min(),
        min_tail_ess=active.ess_tail.min(),
        parameters=fit.parameter_summary.loc[~fit.parameter_summary.fixed].to_dict(
            "index"
        ),
        chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
        diagnostic_groups=diagnostic_groups(fit, model),
        ancestral=[],
        calibration={},
        recovery={},
        stages=[],
    )
    if fit.complete:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            anc = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, len(case["labels"]), model_fit=fit, probability_method="indicator"
            )
        diag = anc["probability_diagnostics"].loc[tree.ntips :]
        indicators = diag.loc[~diag.fixed]
        row["probability_diagnostics"] = dict(
            undefined_mcse=int(indicators.mcse_mean.isna().sum()),
            max_rhat=indicators.rhat.max(),
            min_bulk_ess=indicators.ess_bulk.min(),
            max_mcse=indicators.mcse_mean.max(),
            failed=int((indicators.status != "passed").sum()),
        )
        for node in range(tree.ntips, tree.nnodes):
            d = diag.loc[node]
            row["ancestral"].append(
                dict(
                    node=node, probability=d["mean"].tolist(), mcse=d.mcse_mean.tolist()
                )
            )
        truth = {"root_liability": case["truth_liabilities"][-1]}
        truth.update(
            {
                f"log_gap[{i}]": float(np.log(v))
                for i, v in enumerate(np.diff(case["truth_cuts"]))
            }
        )
        for name, value in truth.items():
            if name not in row["parameters"]:
                continue
            d = row["parameters"][name]
            rec = dict(
                covered=d["lower"] <= value <= d["upper"],
                error=(d["mean"] - value)
                / (np.sqrt(case["branch_units"]) if name == "root_liability" else 1),
                truth=value,
                lower=d["lower"],
                upper=d["upper"],
            )
            row["recovery"][name] = rec
            if case["sbc"]:
                # Independent chain-specific draw indices supply coarse ranks.
                values = (
                    fit.root_draws
                    if name == "root_liability"
                    else np.log(np.diff(fit.threshold_draws, axis=2))[
                        :, :, int(name[8:-1])
                    ]
                )
                rng = np.random.default_rng([task["seed"], 731])
                chosen = values[np.arange(4), rng.integers(values.shape[1], size=4)]
                row["calibration"][name] = dict(rec, rank=int((chosen < value).sum()))
    temporary = path.with_suffix(".tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(
            stream,
            liabilities=fit.group_liability_draws,
            thresholds=fit.threshold_draws,
            node_groups=fit.node_groups,
        )
    temporary.replace(path.with_suffix(".npz"))
    row["draw_sha256"] = hashlib.sha256(
        path.with_suffix(".npz").read_bytes()
    ).hexdigest()
    temporary.write_text(json.dumps(clean(row), sort_keys=True, allow_nan=False))
    temporary.replace(path)
    return case["id"], task["variant"], fit.converged


def select(report, records):
    """Require material coordinate and indicator efficiency improvements."""
    candidates = []
    for variant in SCHEDULES[1:]:
        pairs = [p for p in report["pairs"] if p["variant"] == variant]
        ratios = [p["minimum_bulk_ess_per_second_ratio"] for p in pairs]
        a = [r for r in records if r["task"]["variant"] == "gibbs"]
        b = [r for r in records if r["task"]["variant"] == variant]
        indicator = []
        for x, y in zip(a, b):
            ex, ey = (
                z.get("probability_diagnostics", {}).get("min_bulk_ess") for z in (x, y)
            )
            if ex and ey:
                indicator.append((ey / y["seconds"]) / (ex / x["seconds"]))
        geo = (
            float(np.exp(np.log(ratios).mean()))
            if ratios and all(x and np.isfinite(x) and x > 0 for x in ratios)
            else None
        )
        ig = (
            float(np.exp(np.log(indicator).mean()))
            if len(indicator) == len(a)
            else None
        )
        eligible = (
            all(r["complete"] for r in b)
            and geo is not None
            and geo >= 1.2
            and ig is not None
            and ig >= 1
            and sum(r["converged"] for r in b) >= sum(r["converged"] for r in a)
            and sum(r["probability_diagnostics"]["undefined_mcse"] for r in b)
            <= sum(r["probability_diagnostics"]["undefined_mcse"] for r in a)
        )
        candidates.append(
            dict(
                schedule=variant,
                coordinate_ratio=geo,
                indicator_ratio=ig,
                eligible=eligible,
            )
        )
    winners = [x for x in candidates if x["eligible"]]
    return dict(
        schedule=max(winners, key=lambda x: x["coordinate_ratio"])["schedule"]
        if winners
        else "single",
        candidates=candidates,
        spec_sha256=digest(SPEC),
    )


def main():
    """Fit fixed tasks or rescore their immutable posterior archives."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--phase", choices=("development", "confirmation"), required=True
    )
    parser.add_argument("--stage", choices=("fit", "score", "all"), default="all")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-subtrees"
    )
    parser.add_argument(
        "--selection", type=Path, default=HERE / "threshold-subtree-selection.json"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    cache = args.cache.resolve()
    cache.mkdir(parents=True, exist_ok=True)
    manifest = cache / f"{args.phase}.manifest"
    selection_path = args.selection
    if args.stage != "score":
        if manifest.exists():
            tasks = json.loads(manifest.read_text())
        else:
            selection = (
                json.loads(selection_path.read_text())
                if args.phase == "confirmation"
                else None
            )
            if selection is not None and selection["spec_sha256"] != digest(SPEC):
                raise ValueError("Selection does not match frozen design")
            inputs = cases(args.phase)
            with multiprocessing.get_context("spawn").Pool(args.jobs) as pool:
                pilots = dict(pool.map(pilot, inputs))
            source = provenance()
            source["subtree_study_ast_sha256"] = study_source_hash()
            # Even if no candidate earns promotion, confirm the most efficient
            # development alternative, explicitly labeled exploratory.
            candidate = (
                None
                if selection is None
                else selection.get("confirmation_candidate", selection["schedule"])
            )
            schedules = SCHEDULES if selection is None else ("single", candidate)
            tasks = []
            for case in inputs:
                for schedule in schedules:
                    ratio = pilots[case["id"]]["single"] / pilots[case["id"]][schedule]
                    target = (4000 if args.phase == "development" else 8000) * ratio
                    steps = int(np.clip(round(target / 20) * 20, 1000, 32000))
                    task = dict(
                        phase=args.phase,
                        case=case,
                        variant="gibbs" if schedule == "single" else schedule,
                        subtree_schedule=schedule,
                        controls=dict(
                            nchains=4, nsteps=steps, burnin=steps // 5, thin=1
                        ),
                        seed=int(
                            digest([20261203, args.phase, case["id"], schedule])[:16],
                            16,
                        ),
                        pilot_cpu=pilots[case["id"]],
                        provenance=source,
                        spec_sha256=digest(SPEC),
                        selection=selection,
                    )
                    task["key"] = digest(task)
                    task["path"] = str(cache / (task["key"] + ".json"))
                    tasks.append(task)
            manifest.write_text(json.dumps(tasks, indent=2) + "\n")
        with multiprocessing.get_context("spawn").Pool(args.jobs) as pool:
            for result in pool.imap_unordered(fit_task, tasks):
                print(result, flush=True)
    if args.stage != "fit":
        tasks = json.loads(manifest.read_text())
        for task in tasks:
            task["path"] = str(cache / (task["key"] + ".json"))
        report = score(tasks)
        report["scoring_provenance"]["subtree_study_ast_sha256"] = study_source_hash()
        records = read_records(tasks)
        report["spec"] = SPEC
        report["coordinate_groups"] = [
            dict(
                id=r["task"]["case"]["id"],
                variant=r["task"]["variant"],
                groups=r["diagnostic_groups"],
            )
            for r in records
        ]
        report["timing_note"] = (
            "CPU seconds for paired efficiency; wall seconds retained in "
            "individual caches. Pilot-matched budgets are approximate."
        )
        if args.phase == "development":
            choice = select(report, records)
            choice["confirmation_candidate"] = (
                choice["schedule"]
                if choice["schedule"] != "single"
                else max(choice["candidates"], key=lambda x: x["coordinate_ratio"])[
                    "schedule"
                ]
            )
            if (
                selection_path.exists()
                and json.loads(selection_path.read_text()) != choice
            ):
                raise ValueError("Refusing to change frozen selection")
            selection_path.write_text(json.dumps(choice, indent=2) + "\n")
            report["selection"] = choice
        output = args.output or HERE / f"results-threshold-subtrees-{args.phase}.json"
        output.write_text(json.dumps(clean(report), indent=2, allow_nan=False) + "\n")
        print(output, flush=True)


if __name__ == "__main__":
    main()
