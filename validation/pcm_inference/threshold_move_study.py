"""Prespecified threshold move ablation, long-chain checks and held-out validation.

Public sampler choices stay Gibbs/blocked. Research schedules are private,
fixed before sampling, and recorded in checkpoint provenance. Score-only stages
load manifests without rebuilding inputs or refitting. Large caches are ignored.
"""

import argparse
import ast
import cProfile
import hashlib
import json
import multiprocessing
import os
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src.traits._threshold_model import ThresholdTreeModel
from validation.pcm_inference.compare_threshold_samplers import (
    clean,
    digest,
    source_provenance,
)
from validation.pcm_inference.research.threshold.fit import _fit
from validation.pcm_inference.run_validation import StripDocstrings, task_tree

HERE = Path(__file__).resolve().parent
SCHEDULES = {
    "gibbs": (),
    "scale": ("scale",),
    "shift": ("shift",),
    "both": ("scale", "shift"),
}
SPEC = dict(
    version=1,
    development=(
        "16 frozen earlier datasets plus 16 independently generated "
        "multigap/fixed-root datasets; four schedules."
    ),
    selection=(
        "Largest geometric mean of per-dataset minimum active-coordinate bulk "
        "ESS/fit-second ratios to Gibbs. Equal dataset weights; every "
        "complete fit included even when mixing fails. Incomplete candidate "
        "fits disqualify a schedule. Ties prefer fewer added moves. "
        "Ancestor-indicator efficiency and mixing failures reported "
        "separately."
    ),
    confirmation=(
        "256 independent factorial datasets: 2 sizes (16,64) x 4 shapes x 4 "
        "category counts (2..5) x 2 root treatments x 4 observation "
        "scenarios. Freeze selected schedule before generating held-out "
        "observations."
    ),
    scenarios=["prior", "missing_zero", "rare", "absent"],
    calibration=(
        "Only prior and missing_zero scenarios. Rare/absent scenarios have "
        "fixed generating values, not SBC. Fixed parameters excluded from "
        "coverage/ranks."
    ),
    long_chains=(
        "Earlier blocked failures binary_sbc/45, ordered_absent/37, "
        "ordered_rare/37; both original Gibbs and both-move schedules; 10000 "
        "then 40000 total sweeps using checkpoints."
    ),
    scaling=(
        "256 and 1024 tips, balanced and asymmetric, three and five "
        "categories; Gibbs and frozen candidate; short runs test "
        "cost/support, not convergence."
    ),
    public_default=(
        "Gibbs remains default regardless of these results; evaluate the "
        "optional blocked preset."
    ),
)


def provenance():
    """Record the executable library, study and independent target."""
    result = source_provenance()
    for path in (Path(__file__), HERE / "threshold_multigap_reference.py"):
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def generate_case(identity, *, n, shape, k, fixed, scenario, seed, units):
    """Generate independent Gaussian edge innovations and interval observations.

    This does not call the production simulator, model, or threshold helpers.
    Missing/zero cases retain occasional known internal categories. Rare/absent
    conditions use fixed extreme generating parameters without filtering draws.
    """
    rng = np.random.default_rng(seed)
    tree, oldunits, shape_name = task_tree(n, shape, int(rng.integers(2**32)))
    for node in tree[:-1]:
        node._dist *= units / oldunits
    if scenario == "missing_zero":
        tree[0]._dist = 0.0
    tree._update()
    scale = np.sqrt(units)
    priors = dict(
        root_mean=0.0,
        root_sd=2 * scale,
        log_gap_mean=np.log(scale) - 0.5,
        log_gap_sd=0.7,
    )
    root = rng.normal(0, 2) * scale
    logs = rng.normal(priors["log_gap_mean"], priors["log_gap_sd"], k - 2)
    if scenario in ("rare", "absent"):
        if k == 2:
            root = (-2.5 if scenario == "rare" else -6.0) * scale
        else:
            root = 0.3 * scale
            logs[:] = np.log((2.5 if scenario == "rare" else 8.0) * scale)
    cuts = np.r_[0.0, np.cumsum(np.exp(logs))]
    liability = np.empty(tree.nnodes)
    liability[-1] = root
    for node in tree.traverse("preorder"):
        if node.up is not None:
            liability[node.idx] = liability[node.up.idx] + rng.normal() * np.sqrt(
                node.dist
            )
    states = np.zeros(tree.nnodes, dtype=int)
    for cut in cuts:
        states += liability >= cut
    observed = [int(s) if i < n else None for i, s in enumerate(states)]
    if scenario == "missing_zero":
        for i in range(1, n, 3):
            observed[i] = None
        if tree.nnodes > n + 1:
            observed[n] = int(states[n])
    return dict(
        id=identity,
        newick=tree.write(None, dist_formatter="%.17g"),
        labels=list(range(k)),
        observed=observed,
        truth_liabilities=liability.tolist(),
        truth_cuts=cuts.tolist(),
        priors=priors,
        root_fixed=float(root) if fixed else None,
        shape=shape_name,
        branch_units=units,
        scenario=scenario,
        ntips=n,
        sbc=scenario in ("prior", "missing_zero"),
    )


def study_cases(phase):
    """Use disjoint streams and fixed designs without selecting by new outcomes."""
    if phase in ("development", "long"):
        original = json.loads(
            (HERE / "fixtures/threshold_blocked_cases.json").read_text()
        )["cases"]
        if phase == "long":
            ids = {
                "threshold/binary_sbc/45",
                "threshold/ordered_absent/37",
                "threshold/ordered_rare/37",
            }
            return [
                dict(
                    c, root_fixed=None, sbc=False, scenario="previous_failure", ntips=64
                )
                for c in original
                if c["id"] in ids
            ]
        cases = [
            dict(c, root_fixed=None, sbc=False, scenario="previous_stress", ntips=64)
            for c in original
        ]
        for i in range(16):
            cases.append(
                generate_case(
                    f"development/multigap/{i}",
                    n=32,
                    shape=i % 4,
                    k=4 + (i // 4) % 2,
                    fixed=bool(i // 8),
                    scenario="prior",
                    seed=[20261101, i],
                    units=[0.01, 1.0, 100.0][i % 3],
                )
            )
        return cases
    cases = []
    if phase == "confirmation":
        import itertools

        design = itertools.product(
            (16, 64), range(4), range(2, 6), (False, True), SPEC["scenarios"]
        )
        for i, (n, shape, k, fixed, scenario) in enumerate(design):
            cases.append(
                generate_case(
                    f"confirmation/{i:03d}",
                    n=n,
                    shape=shape,
                    k=k,
                    fixed=fixed,
                    scenario=scenario,
                    seed=[20261102, i],
                    units=[0.01, 1.0, 100.0][i % 3],
                )
            )
    elif phase == "scaling":
        import itertools

        for i, (n, shape, k) in enumerate(
            itertools.product((256, 1024), (0, 1), (3, 5))
        ):
            cases.append(
                generate_case(
                    f"scaling/{i}",
                    n=n,
                    shape=shape,
                    k=k,
                    fixed=False,
                    scenario="prior",
                    seed=[20261103, i],
                    units=1.0,
                )
            )
    return cases


def make_tasks(phase, cache, selection=None):
    """Freeze seeds, schedules, controls and numerical provenance in each cache key."""
    source = provenance()
    if phase in ("confirmation", "scaling") and selection is None:
        raise ValueError(
            "Freeze a development selection before creating held-out tasks."
        )
    if selection is not None and (
        selection["spec_sha256"] != digest(SPEC)
        or selection["candidate"] not in ("scale", "shift", "both")
        or tuple(selection["schedule"]) != SCHEDULES[selection["candidate"]]
    ):
        raise ValueError("Selection does not match the frozen design and schedule.")
    variants = (
        list(SCHEDULES)
        if phase == "development"
        else ["gibbs", "both"]
        if phase == "long"
        else ["gibbs", selection["candidate"]]
    )
    tasks = []
    for case in study_cases(phase):
        controls = dict(nchains=4, nsteps=4000, burnin=1000, thin=2)
        if phase == "development":
            controls.update(nsteps=2500, burnin=500)
        if phase == "long":
            controls.update(nsteps=40000, burnin=2000, thin=4)
        if phase == "scaling":
            controls.update(nsteps=1000, burnin=250, thin=4)
        for variant in variants:
            task = dict(
                phase=phase,
                case=case,
                variant=variant,
                schedule=SCHEDULES[variant],
                controls=controls,
                seed=int(digest([20261104, phase, case["id"], variant])[:16], 16),
                provenance=source,
                spec_sha256=digest(SPEC),
                selection=selection,
            )
            task["key"] = digest(task)
            task["path"] = str(cache / (task["key"] + ".json"))
            tasks.append(task)
    return tasks


def fit_task(task):
    """Save per-fit timing, paired state/cut draws and diagnostics."""
    path = Path(task["path"])
    if path.exists():
        saved = json.loads(path.read_text())
        archive = path.with_suffix(".npz")
        if (
            saved["key"] != task["key"]
            or not archive.exists()
            or hashlib.sha256(archive.read_bytes()).hexdigest() != saved["draw_sha256"]
        ):
            raise ValueError("Invalid cached fit: " + str(path))
        return task["case"]["id"], task["variant"], "cached"
    case = task["case"]
    tree = toytree.tree(case["newick"])
    data = pd.Series(
        [None if x is None else case["labels"][x] for x in case["observed"]], name="X"
    )
    data.attrs["metadata"] = {
        "state_labels": tuple(case["labels"]),
        "value_kind": "categorical",
    }
    start = time.perf_counter()
    model = ThresholdTreeModel(
        tree,
        data,
        len(case["labels"]),
        root_state=case["root_fixed"],
        priors=case["priors"],
    )
    if task["variant"] != "gibbs":
        model._joint_move_schedule = tuple(task["schedule"])
    controls = task["controls"]
    base = dict(sampler="gibbs" if task["variant"] == "gibbs" else "blocked")
    stages = []
    if task["phase"] == "long":
        storage = path.with_suffix(".chains")
        initial = dict(controls, nsteps=10000)
        first = _fit(
            model,
            seed=task["seed"],
            **initial,
            **base,
            storage_path=storage,
            checkpoint_interval=1000,
        )
        stages.append(
            dict(
                nsteps=10000,
                complete=first.complete,
                converged=first.converged,
                max_rhat=first.diagnostics.rhat.max(),
                min_bulk_ess=first.diagnostics.ess_bulk.min(),
            )
        )
        fit = _fit(
            model,
            seed=None,
            **controls,
            **base,
            storage_path=storage,
            resume=True,
            checkpoint_interval=1000,
        )
    else:
        fit = _fit(model, seed=task["seed"], **controls, **base)
    seconds = time.perf_counter() - start
    diag = fit.diagnostics.loc[~fit.diagnostics.fixed]
    params = fit.parameter_summary.loc[~fit.parameter_summary.fixed]
    result = dict(
        key=task["key"],
        task=task,
        complete=fit.complete,
        converged=fit.converged,
        seconds=seconds,
        execution_provenance=fit.execution_provenance,
        max_rhat=diag.rhat.max(),
        min_bulk_ess=diag.ess_bulk.min(),
        min_tail_ess=diag.ess_tail.min(),
        parameters=params.to_dict("index"),
        chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
        stages=stages,
        ancestral=[],
        calibration={},
        recovery={},
        observation_counts=[
            case["observed"].count(i) for i in range(len(case["labels"]))
        ],
    )
    if fit.complete:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            anc = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, len(case["labels"]), model_fit=fit, probability_method="indicator"
            )
        probs = anc["probability_diagnostics"]
        indicators = probs.loc[~probs.fixed]
        result["probability_diagnostics"] = dict(
            undefined_mcse=int(indicators.mcse_mean.isna().sum()),
            max_rhat=indicators.rhat.max(),
            min_bulk_ess=indicators.ess_bulk.min(),
        )
        for node in range(tree.ntips, tree.nnodes):
            rows = probs.loc[node]
            result["ancestral"].append(
                dict(
                    node=node,
                    probability=rows["mean"].tolist(),
                    mcse=rows.mcse_mean.tolist(),
                )
            )
        root = fit.root_draws
        quantities = {}
        if case["root_fixed"] is None:
            quantities["root_liability"] = (root, case["truth_liabilities"][-1])
        for i in range(len(case["labels"]) - 2):
            gap = fit.threshold_draws[:, :, i + 1] - fit.threshold_draws[:, :, i]
            truth = case["truth_cuts"][i + 1] - case["truth_cuts"][i]
            quantities[f"log_gap[{i}]"] = (np.log(gap), np.log(truth))
        rng = np.random.default_rng(np.random.SeedSequence([task["seed"], 17]))
        index = rng.integers(root.shape[1], size=root.shape[0])
        for name, (draws, truth) in quantities.items():
            row = params.loc[name]
            record = dict(
                covered=row.lower <= truth <= row.upper,
                error=(row["mean"] - truth)
                / (np.sqrt(case["branch_units"]) if name == "root_liability" else 1),
                lower=row.lower,
                upper=row.upper,
                truth=truth,
            )
            result["recovery"][name] = record
            if case["sbc"]:
                result["calibration"][name] = dict(
                    record,
                    rank=int(np.sum(draws[np.arange(len(index)), index] < truth)),
                )
        # One preselected internal liability per tree adds ancestral uncertainty
        # to SBC, excluding the root and any directly observed/zero-contracted group.
        for node in range(tree.ntips, tree.nnodes - 1):
            group = fit.node_groups[node]
            if model.observed[group] < 0:
                row = fit.liability_summary.loc[node]
                truth = case["truth_liabilities"][node]
                record = dict(
                    covered=row.lower <= truth <= row.upper,
                    error=(row["mean"] - truth) / np.sqrt(case["branch_units"]),
                )
                result["recovery"]["internal_liability"] = record
                if case["sbc"]:
                    draws = fit.group_liability_draws[:, :, group]
                    result["calibration"]["internal_liability"] = dict(
                        record,
                        rank=int(np.sum(draws[np.arange(len(index)), index] < truth)),
                    )
                break
    result["worker_peak_rss_mib"] = (
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    archive = path.with_suffix(".npz")
    temporary = archive.with_suffix(f".{os.getpid()}.tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(
            stream,
            liabilities=fit.group_liability_draws,
            thresholds=fit.threshold_draws,
            node_groups=fit.node_groups,
        )
    temporary.replace(archive)
    result["draw_sha256"] = hashlib.sha256(archive.read_bytes()).hexdigest()
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    temporary.write_text(json.dumps(clean(result), sort_keys=True, allow_nan=False))
    temporary.replace(path)
    return case["id"], task["variant"], fit.converged


def read_records(tasks):
    """Validate saved task identities; scoring never creates a fit."""
    result = []
    for task in tasks:
        path = Path(task["path"])
        if not path.exists():
            raise ValueError("Missing fit: " + str(path))
        r = json.loads(path.read_text())
        if (
            r["key"] != task["key"]
            or digest({k: v for k, v in task.items() if k not in ("path", "key")})
            != task["key"]
            or digest({k: v for k, v in r["task"].items() if k not in ("path", "key")})
            != task["key"]
        ):
            raise ValueError("Task manifest identity mismatch.")
        result.append(r)
    return result


def summarize_recovery(rows):
    """Keep fixed-truth stress conditions distinct from prior calibration."""
    result = {}
    for name in sorted({name for r in rows for name in r["recovery"]}):
        values = [r["recovery"][name] for r in rows if name in r["recovery"]]
        errors = np.array([x["error"] for x in values])
        result[name] = dict(
            n=len(values),
            covered=sum(x["covered"] for x in values),
            bias=errors.mean(),
            rmse=np.sqrt(np.mean(errors**2)),
        )
    return result


def stratify_pairs(pairs):
    """Report heterogeneity without changing the frozen selection statistic."""
    result = {}
    for variant in sorted({p["variant"] for p in pairs}):
        rows = [p for p in pairs if p["variant"] == variant]
        result[variant] = {}
        for field in (
            "n",
            "shape",
            "nstates",
            "root_fixed",
            "scenario",
            "branch_units",
        ):
            groups = {}
            for value in sorted({p[field] for p in rows}):
                group = [p for p in rows if p[field] == value]
                ratios = [
                    p["minimum_bulk_ess_per_second_ratio"]
                    for p in group
                    if p["minimum_bulk_ess_per_second_ratio"] is not None
                ]
                groups[str(value)] = dict(
                    n=len(group),
                    gibbs_converged=sum(p["gibbs_converged"] for p in group),
                    candidate_converged=sum(p["candidate_converged"] for p in group),
                    efficiency_geometric_mean=np.exp(np.mean(np.log(ratios)))
                    if ratios
                    else None,
                    median_runtime_ratio=np.median([p["runtime_ratio"] for p in group]),
                )
            result[variant][field] = groups
    return result


def score(tasks):
    """Keep failures and stratify prior calibration from fixed-truth recovery."""
    records = read_records(tasks)
    variants = list(dict.fromkeys(r["task"]["variant"] for r in records))
    bycase = {}
    for r in records:
        bycase.setdefault(r["task"]["case"]["id"], {})[r["task"]["variant"]] = r
    summaries = {}
    ratios = {v: [] for v in variants if v != "gibbs"}
    for v in variants:
        rows = [r for r in records if r["task"]["variant"] == v]
        calibration = {}
        names = sorted({name for r in rows for name in r["calibration"]})
        for name in names:
            values = [r["calibration"][name] for r in rows if name in r["calibration"]]
            errors = np.array([x["error"] for x in values])
            calibration[name] = dict(
                n=len(values),
                covered=sum(x["covered"] for x in values),
                ranks=np.bincount([x["rank"] for x in values], minlength=5),
                bias=errors.mean(),
                rmse=np.sqrt(np.mean(errors**2)),
            )
        summaries[v] = dict(
            n=len(rows),
            complete=sum(r["complete"] for r in rows),
            converged=sum(r["converged"] for r in rows),
            total_fit_seconds=sum(r["seconds"] for r in rows),
            calibration=calibration,
            recovery_by_scenario={
                scenario: summarize_recovery(
                    [r for r in rows if r["task"]["case"]["scenario"] == scenario]
                )
                for scenario in sorted({r["task"]["case"]["scenario"] for r in rows})
            },
        )
    pairs = []
    for identity, variants_by_case in bycase.items():
        a = variants_by_case["gibbs"]
        for v, b in variants_by_case.items():
            if v == "gibbs":
                continue
            ratio = (
                (b["min_bulk_ess"] / b["seconds"]) / (a["min_bulk_ess"] / a["seconds"])
                if a["complete"]
                and b["complete"]
                and a["min_bulk_ess"]
                and b["min_bulk_ess"]
                else None
            )
            if ratio is not None:
                ratios[v].append(ratio)
            deltas = []
            probability_deltas = []
            for name, pa in a["parameters"].items():
                pb = b["parameters"][name]
                if pa["mcse_mean"] and pb["mcse_mean"]:
                    deltas.append(
                        abs(pa["mean"] - pb["mean"])
                        / np.hypot(pa["mcse_mean"], pb["mcse_mean"])
                    )
            for pa, pb in zip(a["ancestral"], b["ancestral"]):
                for x, y, sx, sy in zip(
                    pa["probability"], pb["probability"], pa["mcse"], pb["mcse"]
                ):
                    if sx is not None and sy is not None and (sx or sy):
                        probability_deltas.append(abs(x - y) / np.hypot(sx, sy))
            case = a["task"]["case"]
            indicators_a = a.get("probability_diagnostics", {})
            indicators_b = b.get("probability_diagnostics", {})
            ess_a = indicators_a.get("min_bulk_ess")
            ess_b = indicators_b.get("min_bulk_ess")
            indicator_ratio = (
                ((ess_b / b["seconds"]) / (ess_a / a["seconds"]))
                if ess_a and ess_b
                else None
            )
            pairs.append(
                dict(
                    id=identity,
                    variant=v,
                    n=case["ntips"],
                    shape=case["shape"],
                    branch_units=case["branch_units"],
                    nstates=len(case["labels"]),
                    root_fixed=case["root_fixed"] is not None,
                    scenario=case["scenario"],
                    gibbs_converged=a["converged"],
                    candidate_converged=b["converged"],
                    minimum_bulk_ess_per_second_ratio=ratio,
                    runtime_ratio=b["seconds"] / a["seconds"],
                    indicator_bulk_ess_per_second_ratio=indicator_ratio,
                    gibbs_indicator_undefined_mcse=indicators_a.get("undefined_mcse"),
                    candidate_indicator_undefined_mcse=indicators_b.get(
                        "undefined_mcse"
                    ),
                    max_parameter_difference_mcse=max(deltas, default=None),
                    max_probability_difference_mcse=max(
                        probability_deltas, default=None
                    ),
                    gibbs_max_rhat=a["max_rhat"],
                    candidate_max_rhat=b["max_rhat"],
                    gibbs_min_bulk_ess=a["min_bulk_ess"],
                    candidate_min_bulk_ess=b["min_bulk_ess"],
                )
            )
    efficiency = {
        v: dict(
            geometric_mean=float(np.exp(np.mean(np.log(r)))),
            median=float(np.median(r)),
            minimum=min(r),
            maximum=max(r),
        )
        for v, r in ratios.items()
        if r
    }
    rows = [
        dict(
            id=r["task"]["case"]["id"],
            variant=r["task"]["variant"],
            complete=r["complete"],
            converged=r["converged"],
            seconds=r["seconds"],
            max_rhat=r["max_rhat"],
            min_bulk_ess=r["min_bulk_ess"],
            worker_peak_rss_mib=r.get("worker_peak_rss_mib"),
            stages=r["stages"],
            probability_diagnostics=r.get("probability_diagnostics"),
            observation_counts=r.get(
                "observation_counts",
                [
                    r["task"]["case"]["observed"].count(i)
                    for i in range(len(r["task"]["case"]["labels"]))
                ],
            ),
        )
        for r in records
    ]
    return clean(
        dict(
            spec=SPEC,
            fit_provenance=tasks[0]["provenance"],
            scoring_provenance=provenance(),
            phase=tasks[0]["phase"],
            summaries=summaries,
            efficiency=efficiency,
            strata=stratify_pairs(pairs),
            indicator_efficiency={
                v: dict(
                    ndefined=sum(
                        p["variant"] == v
                        and p["indicator_bulk_ess_per_second_ratio"] is not None
                        for p in pairs
                    ),
                    ratios=[
                        p["indicator_bulk_ess_per_second_ratio"]
                        for p in pairs
                        if p["variant"] == v
                    ],
                    interpretation=(
                        "Defined minima only; undefined MCSE counts remain separate."
                    ),
                )
                for v in variants
                if v != "gibbs"
            },
            pairs=pairs,
            rows=rows,
            keys=[t["key"] for t in tasks],
        )
    )


def select_candidate(report):
    """Select from development data only, using the recorded fixed decision rule."""
    if report["phase"] != "development":
        raise ValueError("Only development data may select a schedule.")
    eligible = [
        v
        for v in ("scale", "shift", "both")
        if report["summaries"][v]["complete"] == report["summaries"][v]["n"]
    ]
    if not eligible:
        raise ValueError("No candidate completed every development fit.")
    candidate = max(
        eligible,
        key=lambda v: (report["efficiency"][v]["geometric_mean"], -len(SCHEDULES[v])),
    )
    return dict(
        candidate=candidate,
        schedule=SCHEDULES[candidate],
        spec_sha256=digest(SPEC),
        development_report_sha256=digest(report),
        criterion=SPEC["selection"],
        development_efficiency=report["efficiency"],
    )


def profile_moves(output):
    """Profile components separately from the timed comparison experiments."""
    case = generate_case(
        "profile",
        n=64,
        shape=1,
        k=4,
        fixed=False,
        scenario="prior",
        seed=18293,
        units=1.0,
    )
    task = dict(
        case=case,
        variant="both",
        schedule=SCHEDULES["both"],
        phase="profile",
        provenance=provenance(),
        controls=dict(nchains=2, nsteps=600, burnin=100, thin=2),
        seed=19283,
    )
    task["key"] = digest(task)
    cache = HERE / "cache-v1-threshold-moves" / "profiles"
    cache.mkdir(parents=True, exist_ok=True)
    task["path"] = str(cache / f"{task['key']}.json")
    # Profiling must execute the fit even if an earlier profile was cached.
    Path(task["path"]).unlink(missing_ok=True)
    profiler = cProfile.Profile()
    profiler.runcall(fit_task, task)
    import pstats

    stats = pstats.Stats(profiler)
    rows = []
    for (filename, line, name), (
        primitive,
        calls,
        own,
        cumulative,
        _,
    ) in stats.stats.items():
        if "_threshold_" in filename and name in (
            "_sweep",
            "_joint_scale",
            "_joint_shift",
            "_scale_candidate",
            "_update_gaps",
            "sample",
            "joint_log_density",
        ):
            rows.append(
                dict(
                    function=name,
                    calls=calls,
                    own_seconds=own,
                    cumulative_seconds=cumulative,
                )
            )
    report = dict(
        task=task,
        functions=rows,
        interpretation="Nested cumulative timings overlap; profiling run only.",
    )
    output.write_text(json.dumps(report, indent=2) + "\n")


def main():
    """Run independent fit tasks or score their saved manifest without refitting."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--phase",
        choices=("development", "confirmation", "long", "scaling", "profile"),
        required=True,
    )
    parser.add_argument("--stage", choices=("fit", "score", "all"), default="all")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cache", type=Path, default=HERE / "cache-v1-threshold-moves")
    parser.add_argument(
        "--selection", type=Path, default=HERE / "threshold-move-selection.json"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    cache = args.cache.resolve()
    cache.mkdir(parents=True, exist_ok=True)
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.output or HERE / f"results-threshold-moves-{args.phase}.json"
    if args.phase == "profile":
        profile_moves(output)
        return
    manifest = cache / f"{args.phase}.manifest"
    if args.stage == "score":
        tasks = json.loads(manifest.read_text())
        for t in tasks:
            t["path"] = str(cache / (t["key"] + ".json"))
    else:
        selection = (
            json.loads(args.selection.read_text())
            if args.phase in ("confirmation", "scaling")
            else None
        )
        tasks = make_tasks(args.phase, cache, selection)
        manifest.write_text(json.dumps(clean(tasks), indent=2) + "\n")
    if args.stage in ("fit", "all"):
        context = multiprocessing.get_context("spawn")
        # Fresh workers in the scaling phase make peak RSS attributable to a case.
        with context.Pool(
            args.jobs, maxtasksperchild=1 if args.phase == "scaling" else None
        ) as pool:
            for i, result in enumerate(
                pool.imap_unordered(fit_task, tasks, chunksize=1), 1
            ):
                print(f"{i}/{len(tasks)} {result}", flush=True)
    if args.stage in ("score", "all"):
        report = score(tasks)
        output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        if args.phase == "development":
            choice = select_candidate(report)
            if args.selection.exists():
                existing = json.loads(args.selection.read_text())
                if any(
                    existing[k] != clean(choice)[k]
                    for k in (
                        "candidate",
                        "schedule",
                        "spec_sha256",
                        "criterion",
                        "development_efficiency",
                    )
                ):
                    raise ValueError(
                        "Existing selection differs; use a new study path."
                    )
                # Rescoring must not overwrite the decision already used to create
                # held-out tasks merely because scoring provenance has changed.
                choice = existing
            else:
                args.selection.write_text(json.dumps(clean(choice), indent=2) + "\n")
                frozen = args.selection.with_name(
                    args.selection.stem + "-development.json"
                )
                frozen.write_text(json.dumps(report, indent=2) + "\n")
            print("FROZEN SELECTION", choice, flush=True)
        print(json.dumps(report["summaries"], indent=2), flush=True)


if __name__ == "__main__":
    main()
