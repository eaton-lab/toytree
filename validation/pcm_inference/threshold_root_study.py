"""Root probability calibration and frozen blocked-OU confirmation.

Run fit/reference/score separately. Cached tasks include numerical provenance;
score reads saved summaries and checksum-verified draws without refitting.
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
import pandas as pd
import toytree
from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_ou_study import (
    ROOT,
    build_tasks,
    generate,
    provenance,
    write_json,
)
from validation.pcm_inference.threshold_ou_joint_study import diagnostics
from validation.pcm_inference.threshold_root_reference import CASES, integrate

VERSION = "threshold-root-v1"


def source_record():
    """Track numerical code and environment; ignore comments and docstrings."""
    source = provenance()
    for path in [
        Path(__file__),
        Path(__file__).with_name("threshold_root_reference.py"),
        Path(__file__).with_name("threshold_ou_joint_study.py"),
    ]:
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        source["files"][str(path.relative_to(ROOT))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    source["sha256"] = hashlib.sha256(
        json.dumps(
            {k: source[k] for k in ["files", "environment"]}, sort_keys=True
        ).encode()
    ).hexdigest()
    return source


def calibration_settings(name):
    """Match each independent analytic target's priors, roots, regimes and cuts."""
    case = CASES[name]
    tree = toytree.tree("(a:.3,b:.6,c:1);")
    data = pd.Series(case.get("states", [0, 1, 2]))
    cuts = case.get("cuts", [0, 0.8])
    settings = dict(model=case["model"], thresholds=cuts)
    priors = {}
    free = case["free"]
    if case["root"] != "optimum":
        settings["root_state"] = case["root"]
    if "gap0" in free:
        settings["thresholds"] = None
        priors.update(
            log_gap_mean=[free[f"gap{i}"][0] for i in range(len(cuts) - 1)],
            log_gap_sd=[free[f"gap{i}"][1] for i in range(len(cuts) - 1)],
        )
    if case["model"] == "OU":
        settings.update(alpha=case["alpha"], optimum=case["optima"][0])
        if "log_alpha" in free:
            settings["alpha"] = None
            priors.update(zip(["log_alpha_mean", "log_alpha_sd"], free["log_alpha"]))
        if "codes" in case:
            settings["regime"] = pd.Series(case["codes"] + [0])
            settings["optimum"] = {i: None for i in range(len(case["optima"]))}
            priors["optimum_mean"] = {
                i: free[f"theta{i}"][0] for i in range(len(case["optima"]))
            }
            priors["optimum_sd"] = {
                i: free[f"theta{i}"][1] for i in range(len(case["optima"]))
            }
        elif "theta0" in free:
            settings["optimum"] = None
            priors.update(zip(["optimum_mean", "optimum_sd"], free["theta0"]))
    return tree, data, len(cuts) + 1, dict(settings, priors=priors), {}, {}


def tasks_for(cache, source, panel, mode):
    """Freeze new streams before fitting; preserve the difficult development data."""
    tasks = []
    if panel == "calibration":
        for j, name in enumerate(CASES):
            for repeat in range(8 if mode == "confirmation" else 2):
                seed = int(
                    np.random.SeedSequence([810743, j, repeat]).generate_state(1)[0]
                )
                tasks.append(
                    dict(
                        id=f"{name}-{repeat:02d}",
                        case=name,
                        fitting_seed=seed,
                        nsteps=6000 if mode == "confirmation" else 1500,
                        burnin=1500 if mode == "confirmation" else 400,
                    )
                )
    else:
        parents = build_tasks(
            argparse.Namespace(mode="confirmation", model="all", cache=cache), source
        )
        for parent in parents:
            if parent.get("sensitivity") or parent["category"] == "scaling":
                continue
            i = parent["replicate"]
            if panel == "confirmation" and i in range(
                12, 36 if mode == "confirmation" else 14
            ):
                nums = np.random.SeedSequence(
                    [871403, i, int(parent["model"] == "regime")]
                ).spawn(3)
                tasks.append(
                    dict(
                        parent,
                        generation_seed=int(nums[0].generate_state(1)[0]),
                        fitting_seed=int(nums[1].generate_state(1)[0]),
                        scoring_seed=int(nums[2].generate_state(1)[0]),
                        nsteps=20000 if mode == "confirmation" else 1500,
                        burnin=5000 if mode == "confirmation" else 400,
                    )
                )
            elif panel == "hard" and parent["id"] == "single-005":
                for repeat in range(2):
                    seed = (
                        parent["fitting_seed"]
                        if repeat == 0
                        else int(np.random.SeedSequence(982614).generate_state(1)[0])
                    )
                    tasks.append(
                        dict(
                            parent,
                            id=f"single-005-repeat-{repeat}",
                            fitting_seed=seed,
                            nsteps=80000 if mode == "confirmation" else 1500,
                            burnin=20000 if mode == "confirmation" else 400,
                        )
                    )
            elif panel == "previous" and parent["id"] in [
                "regime-010",
                "regime-011",
                "single-008",
                "single-009",
                "single-010",
                "single-011",
            ]:
                nums = np.random.SeedSequence(
                    [739021, i, int(parent["model"] == "regime")]
                ).spawn(2)
                tasks.append(
                    dict(
                        parent,
                        generation_seed=int(nums[0].generate_state(1)[0]),
                        fitting_seed=int(nums[1].generate_state(1)[0]),
                        nsteps=20000,
                        burnin=5000,
                    )
                )
    return [
        dict(
            t,
            panel=panel,
            source=source["sha256"],
            version=VERSION,
            path=str(cache / (t["id"] + ".json")),
        )
        for t in tasks
    ]


def run_task(task):
    """Retain complete draws, failed outcomes and paired probability estimators."""
    path = Path(task["path"])
    if path.exists():
        if json.loads(path.read_text())["task"] != task:
            raise ValueError(f"Changed cached task: {path}")
        return task["id"], "cached"
    record = dict(task=task, complete=False, converged=False)
    try:
        tree, data, k, settings, truth, details = (
            calibration_settings(task["case"])
            if task["panel"] == "calibration"
            else generate(task)
        )
        record.update(truth=truth, details=details)
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            wall, cpu = time.perf_counter(), time.process_time()
            fit = tree.pcm.fit_discrete_threshold_mcmc(
                data,
                k,
                **settings,
                sampler="blocked",
                nchains=4,
                nsteps=task["nsteps"],
                burnin=task["burnin"],
                seed=task["fitting_seed"],
                njobs=1,
            )
            record.update(
                complete=fit.complete,
                converged=fit.converged,
                fit_seconds=time.perf_counter() - wall,
                fit_cpu_seconds=time.process_time() - cpu,
                summary=fit.summary.reset_index().to_dict("records"),
                chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
            )
            if not fit.complete:
                raise RuntimeError("Incomplete chain set")
            asr = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, k, model_fit=fit
            )
            from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import (
                _summarize_probability_block,
            )

            state = (fit.root_draws[..., None] >= fit.threshold_draws).sum(axis=-1)
            indicators = (state[..., None] == np.arange(k)).astype(float)
            # Indicator constancy follows only from fixed roots and fixed cuts.
            fixed = np.zeros(k, bool)
            if settings.get("root_state") is not None or (
                fit.root_model == "optimum"
                and fit.optimum_input[int(fit.regime_codes[-1])] is not None
            ):
                fixed[:] = (
                    settings.get("thresholds") is not None
                    or float(fit.root_draws[0, 0]) <= 0
                )
                fixed[0] = True
            root_indicators = _summarize_probability_block(indicators, fixed)
            record.update(
                probability_diagnostics=asr["probability_diagnostics"]
                .reset_index()
                .to_dict("records"),
                root_indicator=[
                    dict(state=i, **row) for i, row in enumerate(root_indicators)
                ],
                root_node=tree.nnodes - 1,
                node_groups=fit.node_groups.tolist(),
            )
        arrays = dict(
            liabilities=fit.group_liability_draws,
            thresholds=fit.threshold_draws,
            root=fit.root_draws,
            process=fit.process_draws if fit.process_draws is not None else np.empty(0),
        )
        if "prefix" in task:
            with np.load(task["prefix"]) as previous:
                length = previous["root"].shape[1]
                for name in arrays:
                    if arrays[name].size:
                        np.testing.assert_array_equal(
                            arrays[name][:, :length], previous[name]
                        )
            record["prefix_identical"] = True
        np.savez_compressed(path.with_suffix(".npz"), **arrays)
        record["draw_sha256"] = hashlib.sha256(
            path.with_suffix(".npz").read_bytes()
        ).hexdigest()
        record["warnings"] = [str(w.message) for w in captured]
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    write_json(path, record)
    return task["id"], record.get(
        "error", f"complete={record['complete']} converged={record['converged']}"
    )


def reference_task(name):
    """Require numerical refinement and a negligible omitted-prior bound."""
    coarse, fine = integrate(name, 2e-8), integrate(name, 2e-10)
    difference = float(
        np.max(np.abs(np.array(coarse["probabilities"]) - fine["probabilities"]))
    )
    if difference > 2e-7 or fine["estimated_error"] + fine["prior_tail_bound"] > 2e-7:
        raise ValueError(f"Unresolved reference: {name}")
    return name, dict(coarse=coarse, fine=fine, refinement_difference=difference)


def saved_optimum_draws(record, process):
    """Match archived columns to their labeled, ordered fitted summaries.

    Regimes use first occurrence in the tree's node order. A clade regime can
    therefore precede the root's regime. The saved fit summary preserves this
    order; checking each mean also detects inconsistent or reordered metadata.
    """
    rows = [r for r in record["summary"] if r["quantity"].startswith("optimum[")]
    names = [r["quantity"] for r in rows]
    if len(rows) != process.shape[-1] - 1 or len(set(names)) != len(names):
        raise ValueError("Saved optimum labels do not match process columns")
    quantities = {}
    for index, row in enumerate(rows):
        draws = process[..., index + 1]
        if not np.isclose(draws.mean(), row["mean"], rtol=1e-12, atol=1e-12):
            raise ValueError("Saved optimum column disagrees with labeled summary")
        quantities[row["quantity"]] = draws
    return quantities


def score(manifest, cache, output):
    """Summarize all outcomes, including failures; use saved fits exclusively."""
    rows, missing, calibration, metrics, ancestry = [], [], [], [], []
    references = (
        json.loads((cache / "references.json").read_text())
        if manifest["panel"] == "calibration"
        else {}
    )
    for task in manifest["tasks"]:
        path = cache / Path(task["path"]).name
        if not path.exists():
            missing.append(task["id"])
            continue
        record = json.loads(path.read_text())
        if record["task"] != task:
            raise ValueError("Cached configuration differs")
        row = dict(id=task["id"], **diagnostics(record))
        rows.append(row)
        if record.get("error") or not record["complete"]:
            continue
        if (
            hashlib.sha256(path.with_suffix(".npz").read_bytes()).hexdigest()
            != record["draw_sha256"]
        ):
            raise ValueError("Draw checksum mismatch")
        root = [
            r
            for r in record["probability_diagnostics"]
            if r["node"] == record["root_node"]
        ]
        row["root_conditional"] = root
        row["root_indicator"] = record["root_indicator"]
        if manifest["panel"] == "calibration":
            for method, estimates in [
                ("conditional", root),
                ("indicator", record["root_indicator"]),
            ]:
                for estimate in estimates:
                    target = references[task["case"]]["fine"]["probabilities"][
                        estimate["state"]
                    ]
                    error, mcse = estimate["mean"] - target, estimate["mcse_mean"]
                    calibration.append(
                        dict(
                            case=task["case"],
                            method=method,
                            state=estimate["state"],
                            error=error,
                            mcse=mcse,
                            passed=mcse is not None and abs(error) <= 6 * mcse + 2e-7,
                            within_two=mcse is not None
                            and abs(error) <= 2 * mcse + 2e-7,
                            diagnostic_status=estimate["status"],
                        )
                    )
            continue
        with np.load(path.with_suffix(".npz")) as arrays:
            truth = record["truth"]
            quantities = dict(
                root_liability=arrays["root"], alpha=arrays["process"][..., 0]
            )
            quantities.update(saved_optimum_draws(record, arrays["process"]))
            quantities.update(
                {
                    f"log_gap[{i}]": np.log(
                        np.diff(arrays["thresholds"], axis=-1)[..., i]
                    )
                    for i in range(arrays["thresholds"].shape[-1] - 1)
                }
            )
            rng = np.random.default_rng(task["scoring_seed"])
            for name, draws in quantities.items():
                if (
                    name == "root_liability"
                    and record["details"]["root_model"] == "fixed"
                ):
                    continue
                lo, hi = np.quantile(draws, [0.05, 0.95])
                chosen = draws[np.arange(4), rng.integers(draws.shape[1], size=4)]
                units = record["details"]["units"]
                factor = (
                    units
                    if name == "alpha"
                    else 1 / np.sqrt(units)
                    if not name.startswith("log_gap")
                    else 1
                )
                metrics.append(
                    dict(
                        id=task["id"],
                        model=task["model"],
                        quantity=name,
                        covered=lo <= truth[name] <= hi,
                        error=(draws.mean() - truth[name]) * factor,
                        rank=int(np.sum(chosen < truth[name])),
                        converged=record["converged"],
                    )
                )
            ntips = len(record["details"]["tip_states"])
            internal = np.arange(ntips, len(record["details"]["node_states"]))
            latent = arrays["liabilities"][
                ..., np.asarray(record["node_groups"])[internal]
            ]
            lo, hi = np.quantile(latent, [0.05, 0.95], axis=(0, 1))
            actual = np.asarray(record["details"]["node_liabilities"])[internal]
            probabilities = np.array(
                [
                    [
                        r["mean"]
                        for r in record["probability_diagnostics"]
                        if r["node"] == n
                    ]
                    for n in internal
                ]
            )
            states = np.asarray(record["details"]["node_states"])[internal]
            onehot = states[:, None] == np.arange(probabilities.shape[1])
            # Nodes within a tree are dependent: retain one coverage/Brier value
            # per dataset, not a fictitious independent sample of all nodes.
            ancestry.append(
                dict(
                    id=task["id"],
                    liability_coverage90=np.mean((lo <= actual) & (actual <= hi)),
                    brier=np.mean(np.sum((probabilities - onehot) ** 2, axis=1)),
                )
            )
    groups = []
    if metrics:
        frame = pd.DataFrame(metrics)
        for (model, quantity), part in frame.groupby(["model", "quantity"]):
            groups.append(
                dict(
                    model=model,
                    quantity=quantity,
                    n=len(part),
                    coverage90=part.covered.mean(),
                    bias=part.error.mean(),
                    rmse=np.sqrt(np.mean(part.error**2)),
                    rank_counts=np.bincount(part["rank"], minlength=5).tolist(),
                )
            )
    precision = []
    if calibration:
        frame = pd.DataFrame(calibration)
        for (case, method, state), part in frame.groupby(["case", "method", "state"]):
            rms = np.sqrt(np.nanmean(part.mcse**2))
            precision.append(
                dict(
                    case=case,
                    method=method,
                    state=int(state),
                    n=len(part),
                    empirical_sd=part.error.std(),
                    rms_mcse=rms,
                    empirical_sd_over_rms_mcse=part.error.std() / rms if rms else None,
                    within_two=int(part.within_two.sum()),
                    exact_gate_passes=int(part.passed.sum()),
                )
            )
    report = dict(
        version=VERSION,
        panel=manifest["panel"],
        mode=manifest["mode"],
        source=manifest["source"],
        missing=missing,
        totals=dict(
            tasks=len(rows),
            complete=sum(r["complete"] for r in rows),
            errors=sum(bool(r.get("error")) for r in rows),
            coordinate_passes=sum(r["converged"] for r in rows),
            probability_passes=sum(r["probabilities_passed"] for r in rows),
        ),
        fits=rows,
        calibration=calibration,
        precision=precision,
        parameter_metrics=groups,
        ancestral_metrics=ancestry,
    )
    write_json(output, report)
    print(json.dumps(report["totals"]), flush=True)


def main():
    """Execute independent tasks or score an existing manifest unchanged."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage", choices=["fit", "reference", "extend", "score"], required=True
    )
    parser.add_argument(
        "--panel",
        choices=["calibration", "confirmation", "hard", "previous"],
        default="confirmation",
    )
    parser.add_argument(
        "--mode", choices=["quick", "confirmation"], default="confirmation"
    )
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    cache = args.cache.resolve()
    cache.mkdir(parents=True, exist_ok=True)
    manifest_path = cache / "manifest.json"
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.stage == "reference":
        with ProcessPoolExecutor(args.jobs) as pool:
            write_json(cache / "references.json", dict(pool.map(reference_task, CASES)))
        return
    if args.stage == "score":
        if args.output is None:
            parser.error("--output is required")
        score(json.loads(manifest_path.read_text()), cache, args.output)
        return
    source = source_record()
    if args.stage == "extend":
        parent = json.loads(manifest_path.read_text())
        if source["sha256"] != parent["source"]["sha256"]:
            raise ValueError("Source changed since initial fit")
        selected = []
        for task in sorted(parent["tasks"], key=lambda t: t["id"]):
            record = json.loads(Path(task["path"]).read_text())
            checks = diagnostics(record)
            if not checks["converged"] or not checks["probabilities_passed"]:
                selected.append(
                    dict(
                        task,
                        id=task["id"] + "-extended",
                        nsteps=80000,
                        prefix=str(Path(task["path"]).with_suffix(".npz")),
                        path=str(cache / (task["id"] + "-extended.json")),
                    )
                )
        manifest = dict(parent, tasks=selected[:4], panel="extended")
        manifest_path = cache / "extended-manifest.json"
    else:
        manifest = dict(
            version=VERSION,
            panel=args.panel,
            mode=args.mode,
            source=source,
            tasks=tasks_for(cache, source, args.panel, args.mode),
        )
    if manifest_path.exists() and json.loads(manifest_path.read_text()) != manifest:
        raise ValueError("Manifest changed; use a new cache")
    write_json(manifest_path, manifest)
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = [pool.submit(run_task, t) for t in manifest["tasks"]]
        for future in as_completed(futures):
            print(future.result(), flush=True)


if __name__ == "__main__":
    main()
