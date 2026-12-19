"""Independent OU threshold recovery, calibration and cost study.

Fits are individually cached with numerical source and seed provenance. Scoring
loads only saved JSON/NPZ files; it never imports or calls the threshold fitter.
Each task owns four serial chains; task-level workers provide parallelism.
"""

import argparse
import ast
import hashlib
import json
import resource
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from validation.pcm_inference.run_validation import StripDocstrings, task_tree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
VERSION = "ou-study-v1"
SPEC = {
    "version": VERSION,
    "seed": 20261002,
    "quick": {"datasets_per_model": 16, "nsteps": 3000, "burnin": 750},
    "confirmation": {"datasets_per_model": 128, "nsteps": 20000, "burnin": 5000},
    "groups": {"sbc": 64, "recovery": 32, "stress": 32},
    "sensitivity": (
        "First 32 datasets per model, wider alpha and narrower " "optimum priors."
    ),
    "extension": (
        "First four nonconverged datasets per model in task order, "
        "80000 sweeps; initial fits retained."
    ),
    "scaling": (
        "Two shapes (balanced, star) at 256 and 1024 tips, " "1000 sweeps / 250 burnin."
    ),
    "chains": 4,
    "thin": 1,
    "sbc_ranks": (
        "One independently selected retained draw per chain "
        "(four posterior draws); report mixing separately."
    ),
    "coverage": (
        "Equal-tailed 90% intervals, all completed fits retained "
        "even if diagnostics fail."
    ),
}


def clean(value):
    """Write strict JSON without losing explicit undefined numeric entries."""
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [clean(v) for v in value]
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, (np.integer, int)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if np.isfinite(value) else None
    return value


def write_json(path, value):
    """Atomically install one complete task or report."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(clean(value), indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def provenance():
    """Hash numerical syntax; prose and notebook edits cannot invalidate fits."""
    paths = sorted(
        path
        for package in ["pcm", "core", "data", "rtree"]
        for path in (ROOT / "toytree" / package).rglob("*.py")
    ) + [
        Path(__file__),
        HERE / "run_validation.py",
        HERE / "references.py",
    ]
    hashes = {}
    for path in paths:
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    import platform
    import sys

    import scipy

    environment = dict(
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        pandas=pd.__version__,
        platform=platform.platform(),
    )
    return dict(
        environment=environment,
        files=hashes,
        sha256=hashlib.sha256(
            json.dumps(
                {"files": hashes, "environment": environment}, sort_keys=True
            ).encode()
        ).hexdigest(),
    )


def generate(task):
    """Propagate independent Gaussian innovations, without production simulators."""
    rng = np.random.default_rng(task["generation_seed"])
    i = task["replicate"]
    n = task.get("ntips", 16 if i % 2 == 0 else 32)
    tree, _, shape = task_tree(n, i % 4, int(rng.integers(2**32)))
    units = [1.0, 0.1, 10.0][(i // 4) % 3]
    height = max(
        sum(a.dist for a in node.iter_ancestors()) + node.dist for node in tree[:n]
    )
    for node in tree[:-1]:
        node._dist *= units / height
    tree._update()
    k = [2, 3, 4][(i // 2) % 3]
    root_model = ["optimum", "prior", "fixed"][(i // 3) % 3]
    labels = ("A", "B") if task["model"] == "regime" else ("global",)
    codes = np.zeros(tree.nnodes, dtype=int)
    if len(labels) == 2:
        if i % 2:
            # Repeated terminal environments across independent parts of the tree.
            codes[:n] = np.arange(n) % 2
        else:
            # One clade: no seed selection to improve replication or separation.
            for node in tree.treenode.children[0].traverse():
                codes[node.idx] = 1
    scale = np.sqrt(units)
    priors = dict(
        root_sd=2 * scale,
        optimum_sd=2 * scale,
        log_alpha_mean=-np.log(units),
        log_alpha_sd=1.0,
        log_gap_mean=np.log(scale),
        log_gap_sd=1.0,
    )
    alpha = float(np.exp(rng.normal(priors["log_alpha_mean"], 1)))
    optima = rng.normal(0, 2 * scale, len(labels))
    logs = rng.normal(np.log(scale), 1, k - 2)
    category = task["category"]
    if category != "sbc":
        alpha = [0.08, 0.7, 2.0, 12.0][(i // 2) % 4] / units
        optima = np.array([0.25] if len(labels) == 1 else [-0.5, 0.6]) * scale
        logs = np.full(k - 2, np.log(0.8 * scale))
        if category == "stress":
            optima *= [0.1, 1.0, 8.0, 1.0][i % 4]
            if i % 4 == 2:
                optima[:] = 4 * scale
    cuts = np.r_[0.0, np.cumsum(np.exp(logs))]
    root = optima[codes[-1]] if root_model == "optimum" else rng.normal(0, 2 * scale)
    if root_model == "fixed":
        root = 0.2 * scale
    latent = np.zeros(tree.nnodes)
    latent[-1] = root
    for node in tree.traverse("preorder"):
        if node.up is None:
            continue
        duration = node.dist
        a = np.exp(-alpha * duration)
        variance = -np.expm1(-2 * alpha * duration) / (2 * alpha)
        latent[node.idx] = (
            a * latent[node.up.idx]
            + (1 - a) * optima[codes[node.idx]]
            + rng.normal() * np.sqrt(variance)
        )
    states = np.digitize(latent, cuts)
    data = pd.Series(states[:n], index=range(n), dtype=float)
    if i % 5 == 1:
        data.iloc[::5] = np.nan
        if tree.nnodes > n + 1:
            data.loc[n] = states[n]
    # Retain an observation in a regime confined to a single terminal branch.
    # This rule depends only on design/missingness, never on realized categories.
    for code in range(len(labels)):
        tips = np.flatnonzero(codes[:n] == code)
        if len(tips) and data.reindex(tips).isna().all():
            data.loc[int(tips[0])] = states[tips[0]]
    if category == "stress" and i % 4 == 3:
        # Declared misspecification: reverse a deterministic subset of observations.
        data.iloc[::4] = k - 1 - data.iloc[::4]
    regimes = pd.Series([labels[c] for c in codes]) if len(labels) == 2 else None
    settings = dict(model="OU", regime=regimes, priors=priors)
    if root_model == "fixed":
        settings["root_state"] = float(root)
    else:
        settings["root_model"] = root_model
    truth = dict(alpha=alpha, root_liability=float(root))
    truth.update(
        {f"optimum[{label!r}]": float(optima[j]) for j, label in enumerate(labels)}
    )
    truth.update({f"log_gap[{j}]": float(v) for j, v in enumerate(logs)})
    if task.get("sensitivity"):
        settings["priors"] = {**priors, "log_alpha_sd": 1.5, "optimum_sd": scale}
    details = dict(
        shape=shape,
        units=units,
        nstates=k,
        root_model=root_model,
        categories_observed=sorted(data.dropna().unique().tolist()),
        regime_design="clade" if i % 2 == 0 else "repeated",
        newick=tree.write(),
        observations=data.to_dict(),
        regime_codes=codes.tolist(),
        generating_priors=priors,
        tip_states=states[:n].tolist(),
        node_states=states.tolist(),
        node_liabilities=latent.tolist(),
    )
    return tree, data, k, settings, truth, details


def fit_task(task):
    """Cache posterior parameter draws and all fit/ancestral diagnostics per task."""
    path = Path(task["path"])
    if path.exists():
        previous = json.loads(path.read_text())
        if previous["task"] != task:
            raise ValueError(f"Cached configuration differs: {path}")
        return previous["id"], "cached"
    start = time.perf_counter()
    record = dict(id=task["id"], task=task, complete=False, converged=False)
    try:
        tree, data, k, settings, truth, details = generate(task)
        record.update(truth=truth, details=details)
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            fit = tree.pcm.fit_discrete_threshold_mcmc(
                data,
                k,
                **settings,
                nchains=4,
                nsteps=task["nsteps"],
                burnin=task["burnin"],
                seed=task["fitting_seed"],
                njobs=1,
            )
            record.update(
                complete=fit.complete,
                converged=fit.converged,
                summary=fit.summary.reset_index().to_dict("records"),
                chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
            )
            if not fit.complete:
                raise RuntimeError(
                    "Incomplete chains; inspect saved chain_diagnostics."
                )
            asr = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, k, model_fit=fit
            )
        quantities = {"alpha": fit.alpha_draws, "root_liability": fit.root_draws}
        quantities.update(
            {
                f"optimum[{label!r}]": fit.optimum_draws[:, :, j]
                for j, label in enumerate(fit.regime_labels)
            }
        )
        log_gaps = np.log(np.diff(fit.threshold_draws, axis=2))
        quantities.update(
            {f"log_gap[{j}]": log_gaps[:, :, j] for j in range(log_gaps.shape[2])}
        )
        # Each task caches the draws needed for coverage/ranks and prior sensitivity.
        # Large latent arrays stay in memory only, avoiding redundant bulk caches.
        np.savez_compressed(path.with_suffix(".npz"), **quantities)
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            truth=truth,
            details=details,
            identifiability=fit.identifiability,
            summary=fit.summary.reset_index().to_dict("records"),
            chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
            warnings=[str(w.message) for w in captured],
            ancestor_probabilities=asr["data"]
            .filter(like="_anc_posterior")
            .iloc[:, 0]
            .tolist(),
            probability_diagnostics=asr["probability_diagnostics"]
            .reset_index()
            .to_dict("records"),
        )
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record["seconds"] = time.perf_counter() - start
    record["worker_peak_rss_mib"] = (
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    )
    write_json(path, record)
    return task["id"], record.get(
        "error", f"complete={record['complete']}, converged={record['converged']}"
    )


def build_tasks(args, source):
    """Freeze every data, fitting and scoring stream before generating data."""
    tasks = []
    model_names = ["single", "regime"] if args.model == "all" else [args.model]
    spec = SPEC[args.mode]
    seeds = np.random.SeedSequence(SPEC["seed"]).spawn(2)
    for model in model_names:
        streams = seeds[["single", "regime"].index(model)].spawn(256)
        for i in range(spec["datasets_per_model"]):
            numbers = [int(s.generate_state(1)[0]) for s in streams[i].spawn(3)]
            category = (
                "sbc"
                if i < (8 if args.mode == "quick" else 64)
                else "recovery"
                if i < (12 if args.mode == "quick" else 96)
                else "stress"
            )
            identity = f"{model}-{i:03d}"
            task = dict(
                id=identity,
                model=model,
                replicate=i,
                category=category,
                generation_seed=numbers[0],
                fitting_seed=numbers[1],
                scoring_seed=numbers[2],
                nsteps=spec["nsteps"],
                burnin=spec["burnin"],
                source=source["sha256"],
                version=VERSION,
            )
            tasks.append(task)
            if args.mode == "confirmation" and i < 32:
                tasks.append({**task, "id": identity + "-prior", "sensitivity": True})
        if args.mode == "confirmation":
            for n in [256, 1024]:
                for shape in [0, 2]:
                    identity = f"{model}-scaling-{n}-{shape}"
                    nums = [
                        int(s.generate_state(1)[0])
                        for s in streams[128 + shape + (n == 1024)].spawn(3)
                    ]
                    tasks.append(
                        dict(
                            id=identity,
                            model=model,
                            replicate=shape,
                            ntips=n,
                            category="scaling",
                            generation_seed=nums[0],
                            fitting_seed=nums[1],
                            scoring_seed=nums[2],
                            nsteps=1000,
                            burnin=250,
                            source=source["sha256"],
                            version=VERSION,
                        )
                    )
    for task in tasks:
        task["path"] = str(args.cache.resolve() / (task["id"] + ".json"))
    return tasks


def score(manifest, output, cache=None):
    """Summarize saved outcomes without constructing models or executing fits."""
    tasks = manifest["tasks"]
    records, missing, metrics = [], [], []
    for task in tasks:
        path = (Path(cache) / Path(task["path"]).name) if cache else Path(task["path"])
        if not path.exists():
            missing.append(task["id"])
            continue
        record = json.loads(path.read_text())
        records.append(record)
        if not record.get("complete") or "error" in record:
            continue
        rng = np.random.default_rng(task["scoring_seed"])
        with np.load(path.with_suffix(".npz")) as arrays:
            for name, truth in record["truth"].items():
                draws = arrays[name]
                # Declared fixed quantities are excluded; a numerically unmoving
                # estimated parameter remains an empirical outcome to inspect.
                if any(
                    row.get("quantity") == name and row.get("fixed", False)
                    for row in record.get("summary", [])
                ):
                    continue
                # Pool errors only after undoing the deliberately varied time
                # units. Interval coverage and ranks are invariant to this map.
                units = record.get("details", {}).get("units", 1.0)
                if name == "alpha":
                    draws, truth = draws * units, truth * units
                elif name == "root_liability" or name.startswith("optimum["):
                    draws, truth = draws / np.sqrt(units), truth / np.sqrt(units)
                elif name.startswith("log_gap["):
                    draws, truth = (
                        draws - 0.5 * np.log(units),
                        truth - 0.5 * np.log(units),
                    )
                lo, hi = np.quantile(draws, [0.05, 0.95])
                selected = draws[np.arange(4), rng.integers(draws.shape[1], size=4)]
                metrics.append(
                    dict(
                        id=task["id"],
                        model=task["model"],
                        category=task["category"],
                        variant=(
                            "extended"
                            if task.get("extended")
                            else "sensitivity"
                            if task.get("sensitivity")
                            else "initial"
                        ),
                        quantity=name,
                        error=float(draws.mean() - truth),
                        covered=bool(lo <= truth <= hi),
                        rank=int(np.sum(selected < truth)),
                        width=float(hi - lo),
                    )
                )
    groups = []
    frame = pd.DataFrame(metrics)
    if not frame.empty:
        for keys, part in frame.groupby(["model", "category", "variant", "quantity"]):
            groups.append(
                dict(
                    zip(["model", "category", "variant", "quantity"], keys),
                    n=len(part),
                    calibration_eligible=keys[1] == "sbc" and keys[2] == "initial",
                    bias=part.error.mean(),
                    rmse=np.sqrt(np.mean(part.error**2)),
                    coverage90=part.covered.mean(),
                    mean_width=part.width.mean(),
                    rank_counts=np.bincount(part["rank"], minlength=5),
                )
            )
    report = dict(
        spec=manifest["spec"],
        source=manifest["source"],
        scoring_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        metric_units={
            "alpha": "alpha * tree_duration",
            "root_liability/optimum": "liability / sqrt(tree_duration)",
            "log_gap": "log_gap - log(tree_duration)/2",
        },
        tasks_expected=len(tasks),
        missing=missing,
        complete=sum(r.get("complete", False) and "error" not in r for r in records),
        converged=sum(r.get("converged", False) and "error" not in r for r in records),
        failures=[dict(id=r["id"], error=r["error"]) for r in records if "error" in r],
        groups=groups,
        runs=[
            {
                k: r.get(k)
                for k in [
                    "id",
                    "complete",
                    "converged",
                    "seconds",
                    "worker_peak_rss_mib",
                ]
            }
            for r in records
        ],
    )
    write_json(output, report)
    return report


def main():
    """Select fit or score stages with an immutable manifest per cache directory."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=["single", "regime", "all"], default="all")
    parser.add_argument("--mode", choices=["quick", "confirmation"], default="quick")
    parser.add_argument(
        "--stage", choices=["fit", "score", "both", "extend"], default="both"
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--subset",
        choices=["all", "initial", "extended"],
        default="all",
        help="Select saved original or extended tasks in the score-only stage.",
    )
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.subset != "all" and args.stage != "score":
        parser.error("--subset applies only to --stage score.")
    args.cache.mkdir(parents=True, exist_ok=True)
    path = args.cache / "manifest.json"
    if args.stage in ("score", "extend"):
        manifest = json.loads(path.read_text())
    else:
        source = provenance()
        manifest = dict(
            spec=SPEC,
            mode=args.mode,
            model=args.model,
            source=source,
            tasks=build_tasks(args, source),
        )
        if path.exists() and json.loads(path.read_text()) != manifest:
            raise ValueError("Cache manifest differs; use a new cache directory.")
        write_json(path, manifest)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = [pool.submit(fit_task, task) for task in manifest["tasks"]]
            for future in as_completed(futures):
                print(*future.result(), flush=True)
    if args.stage == "extend":
        if provenance()["sha256"] != manifest["source"]["sha256"]:
            raise ValueError("Extensions require the original numerical source.")
        extensions = []
        for model in ["single", "regime"]:
            selected = []
            for task in manifest["tasks"]:
                if (
                    task["model"] != model
                    or task.get("sensitivity")
                    or task.get("extended")
                    or task["category"] == "scaling"
                ):
                    continue
                record = json.loads(Path(task["path"]).read_text())
                if not record.get("converged") and len(selected) < 4:
                    selected.append(task)
            for task in selected:
                identity = task["id"] + "-extended"
                extensions.append(
                    {
                        **task,
                        "id": identity,
                        "extended": True,
                        "nsteps": 80000,
                        "path": str(args.cache.resolve() / (identity + ".json")),
                    }
                )
        known = {t["id"] for t in manifest["tasks"]}
        manifest["tasks"].extend(t for t in extensions if t["id"] not in known)
        write_json(path, manifest)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for result in pool.map(fit_task, extensions):
                print(*result, flush=True)
    if args.stage in ("score", "both", "extend"):
        if args.subset != "all":
            manifest = {
                **manifest,
                "tasks": [
                    t
                    for t in manifest["tasks"]
                    if bool(t.get("extended")) == (args.subset == "extended")
                ],
            }
        report = score(manifest, args.output, cache=args.cache)
        print(
            f"Saved {args.output}: "
            f"{report['complete']}/{report['tasks_expected']} complete; "
            f"{report['converged']} converged",
            flush=True,
        )


if __name__ == "__main__":
    main()
