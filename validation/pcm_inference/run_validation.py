#!/usr/bin/env python
"""Cache independent PCM fit tasks and score them without refitting.

Exact numerical gates live in tests/pcm/test_inference_hardening.py. These
studies report recovery diagnostics, including failures and weak identification;
no favorable-simulation acceptance threshold is applied to recovery metrics.
"""

# ruff: noqa: E402
# Environment and repository path must be set before numerical imports.
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

# Avoid BLAS oversubscription in task-level multiprocessing.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np
import pandas as pd
import scipy

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
path_covariance = load_snapshot('validation.pcm_inference.references').path_covariance

HERE = Path(__file__).resolve().parent
SUITES = {
    "threshold": [
        "binary_sbc",
        "ordered_sbc",
        "ordered_rare",
        "ordered_absent",
        "prior_sensitivity",
        "missing_zero_sbc",
    ],
    "multivariate": [
        "BM",
        "BM_error",
        "OU_scalar",
        "OU_error",
        "OU_diagonal",
        "OU_weak",
        "BM_highdim",
    ],
    "correlated": ["independent", "dependent", "independent_rare", "dependent_rare"],
    "regime": ["BM", "OU", "OU_error", "OU_rare"],
    "hidden": ["homogeneous", "weak", "strong", "misspecified"],
    "exact": ["numerical_gates"],
    "gaussian": ["BM", "OU", "EB", "PGLS"],
    "signal": ["K", "lambda", "lambda_error"],
    "discrete": ["ER", "SYM", "ARD"],
    "anova": [
        "fixed_null",
        "fixed_effect",
        "bootstrap_null",
        "bootstrap_effect",
        "estimated_null",
        "estimated_effect",
        "error_null",
        "error_effect",
    ],
    "pglm": ["binomial", "poisson", "negative_binomial", "gamma", "beta"],
}


class StripDocstrings(ast.NodeTransformer):
    """Hash executable syntax so notebook/docstring edits do not invalidate fits."""

    def visit(self, node):
        """Strip documentation nodes before serializing executable syntax."""
        node = super().visit(node)
        if isinstance(
            node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
        ):
            if node.body and isinstance(node.body[0], ast.Expr):
                value = node.body[0].value
                if isinstance(value, ast.Constant) and isinstance(value.value, str):
                    node.body = node.body[1:]
        return node


def provenance():
    """Return numerical-source and dependency provenance, excluding docs."""
    digest = hashlib.sha256()
    paths = (
        sorted((ROOT / "toytree").rglob("*.py"))
        + sorted(HERE.glob("*.py"))
        + [
            ROOT / "tests/pcm/test_inference_hardening.py",
            ROOT / "tests/pcm/test_pgls_anova.py",
            ROOT / "tests/pcm/test_parsimony_indices.py",
            ROOT / "tests/pcm/test_ctmc_pruning.py",
            ROOT / "tests/pcm/test_discrete_hidden_ctmc.py",
            ROOT / "tests/pcm/test_discrete_correlated_ctmc.py",
            ROOT / "tests/pcm/test_correlated_validation.py",
            ROOT / "tests/pcm/test_gaussian_tree.py",
            ROOT / "tests/pcm/test_continuous_regime_ml.py",
            ROOT / "tests/pcm/test_multivariate_gaussian.py",
            ROOT / "tests/pcm/test_fit_multivariate_continuous_ml.py",
            ROOT / "tests/pcm/test_multivariate_ou_gaussian.py",
            ROOT / "tests/pcm/test_multivariate_r_references.py",
            ROOT / "tests/pcm/test_multivariate_validation.py",
            *sorted((ROOT / "tests/pcm").glob("test_threshold_*.py")),
            *sorted((ROOT / "tests/pcm").glob("test_discrete_threshold_*.py")),
        ]
    )
    for path in paths:
        try:
            syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        except SyntaxError:
            continue  # Unimportable legacy scratch files cannot affect these fits.
        digest.update(str(path.relative_to(ROOT)).encode())
        digest.update(syntax.encode())
    return dict(
        source_hash=digest.hexdigest(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        pandas=pd.__version__,
        toytree=toytree.__version__,
    )


def write_json(path, data):
    """Write a complete JSON file atomically, using null for unavailable values."""

    def clean(value):
        if isinstance(value, dict):
            return {key: clean(val) for key, val in value.items()}
        if isinstance(value, (list, tuple)):
            return [clean(val) for val in value]
        if isinstance(value, (float, np.floating)) and not np.isfinite(value):
            return None
        if isinstance(value, np.generic):
            return value.item()
        return value

    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    temporary.write_text(json.dumps(clean(data), indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def task_tree(n, replicate, seed):
    """Cycle tree shape and branch units without choosing favorable replicates."""
    shape = replicate % 4
    if shape == 0:
        tree = toytree.rtree.baltree(n, treeheight=1)
    elif shape == 1:
        tree = toytree.rtree.imbtree(n, treeheight=1)
    elif shape == 2:
        tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(n)) + ");")
    else:
        tree = toytree.rtree.unittree(n, seed=seed)
        for i, node in enumerate(tree[: tree.ntips]):
            node._dist *= 1 + (i % 3) * 0.5
        tree._update()
    units = [1.0, 0.01, 100.0][replicate % 3]
    for node in tree[:-1]:
        node._dist *= units
    tree._update()
    return tree, units, ["balanced", "asymmetric", "star", "non_ultrametric"][shape]


def fit_task(task):
    """Fit one deterministic realization and persist success or failure."""
    path = Path(task["path"])
    if path.exists():
        return "cached"
    start = time.perf_counter()
    record = dict(
        task=task, estimates={}, truth={}, standard_errors={}, converged=False
    )
    try:
        if task["suite"] == "exact":
            result = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "pytest",
                    "tests/pcm/test_inference_hardening.py",
                    "tests/pcm/test_pgls_anova.py",
                    "tests/pcm/test_parsimony_indices.py",
                    "tests/pcm/test_ctmc_pruning.py",
                    "tests/pcm/test_discrete_hidden_ctmc.py",
                    "tests/pcm/test_discrete_correlated_ctmc.py",
                    "tests/pcm/test_correlated_validation.py",
                    "tests/pcm/test_gaussian_tree.py",
                    "tests/pcm/test_continuous_regime_ml.py",
                    "tests/pcm/test_multivariate_gaussian.py",
                    "tests/pcm/test_fit_multivariate_continuous_ml.py",
                    "tests/pcm/test_multivariate_ou_gaussian.py",
                    "tests/pcm/test_multivariate_r_references.py",
                    "tests/pcm/test_multivariate_validation.py",
                    *[
                        str(p.relative_to(ROOT))
                        for p in sorted(
                            (ROOT / "tests/pcm").glob("test_threshold_*.py")
                        )
                    ],
                    *[
                        str(p.relative_to(ROOT))
                        for p in sorted(
                            (ROOT / "tests/pcm").glob("test_discrete_threshold_*.py")
                        )
                    ],
                    "-q",
                ],
                cwd=ROOT,
                text=True,
                capture_output=True,
            )
            record.update(
                converged=result.returncode == 0,
                boundary=False,
                output=result.stdout + result.stderr,
            )
            if result.returncode:
                record["error"] = (
                    "Independent numerical gates failed; inspect task output."
                )
            record["seconds"] = time.perf_counter() - start
            write_json(path, record)
            return "fit"
        streams = np.random.SeedSequence(task["seed"]).spawn(3)
        rng = np.random.default_rng(streams[0])
        tree_seed = int(np.random.default_rng(streams[1]).integers(2**31))
        tree, units, shape = task_tree(task["ntips"], task["replicate"], tree_seed)
        record.update(shape=shape, branch_units=units)
        suite, model = task["suite"], task["model"]
        n = tree.ntips
        if suite in {"gaussian", "signal"} and model != "PGLS":
            # Independent MVN generator, using path incidence and exact kernels.
            V = path_covariance(tree)
            times = np.diag(V)
            rate, mu, alpha, trend = 0.7 / units, 0.4, 0.8 / units, -0.7 / units
            kernel = V
            if model == "OU":
                kernel = (
                    np.exp(-alpha * (times[:, None] + times[None, :] - 2 * V))
                    * (-np.expm1(-2 * alpha * V))
                    / (2 * alpha)
                )
            elif model == "EB":
                kernel = np.expm1(trend * V) / trend
            if suite == "signal":
                lam = [0.0, 0.5, 1.0][task["replicate"] % 3]
                kernel = lam * V + (1 - lam) * np.diag(np.diag(V))
            C = rate * kernel
            error = np.full(n, 0.15) if model == "lambda_error" else None
            if error is not None:
                C += np.diag(error**2)
            y = pd.Series(rng.multivariate_normal(np.full(n, mu), C), name="y")
            if suite == "gaussian":
                fit = tree.pcm.fit_continuous_ml(
                    y.iloc[::-1],
                    model=model,
                    bounds_alpha=(0, 20 / units),
                    bounds_r=(-20 / units, 20 / units),
                )
                record.update(
                    converged=fit.converged,
                    boundary=fit.boundary,
                    message=fit.optimizer_message,
                )
                record["estimates"] = {
                    "mu": fit.mu,
                    "sigma2_original_units": fit.sigma2 * units,
                }
                record["truth"] = {"mu": mu, "sigma2_original_units": rate * units}
                if model == "OU":
                    record["estimates"]["alpha_original_units"] = fit.alpha * units
                    record["truth"]["alpha_original_units"] = alpha * units
                if model == "EB":
                    record["estimates"]["r_original_units"] = fit.r * units
                    record["truth"]["r_original_units"] = trend * units
            elif model == "K":
                fit = tree.pcm.phylogenetic_signal_k(y, nsims=99, seed=streams[2])
                record.update(
                    converged=True,
                    boundary=False,
                    estimates={"K": fit["K"]},
                    pvalue=fit["P-value"],
                )
                # K is descriptive; no general identity K == covariance lambda.
                record["generating_lambda"] = lam
            else:
                fit = tree.pcm.phylogenetic_signal_lambda(y, error=error, intervals=8)
                record.update(
                    converged=fit["converged"],
                    boundary=fit["boundary"],
                    estimates={"lambda": fit["lambda"]},
                    truth={"lambda": lam},
                )
        elif model == "PGLS":
            x = rng.normal(size=n)
            X = np.column_stack([np.ones(n), x])
            beta = np.array([0.3, 0.8])
            V = path_covariance(tree) / tree.treenode.height
            lam = 0.6
            C = 0.5 * (lam * V + (1 - lam) * np.diag(np.diag(V)))
            y = X @ beta + rng.multivariate_normal(np.zeros(n), C)
            data = pd.DataFrame({"x": x, "y": y}, index=tree.get_tip_labels())
            fit = tree.pcm.pgls("y~x", data=data.iloc[::-1])
            record.update(
                converged=fit.converged,
                boundary=fit.lambda_ in fit.lambda_bounds,
                estimates={
                    "intercept": fit.params.iloc[0],
                    "slope": fit.params.iloc[1],
                    "sigma2": fit.sigma2,
                    "lambda": fit.lambda_,
                },
                truth={"intercept": 0.3, "slope": 0.8, "sigma2": 0.5, "lambda": lam},
                standard_errors={
                    "intercept": fit.bse.iloc[0],
                    "slope": fit.bse.iloc[1],
                },
            )
        elif suite == "discrete":
            Q = np.array([[0.0, 0.7], [1.1 if model == "ARD" else 0.7, 0.0]]) / units
            y = tree.pcm.simulate_discrete_trait(
                nstates=2,
                model=model,
                relative_rates=Q,
                state_labels=["absent", "present"],
                tips_only=True,
                seed=streams[2],
            )
            if task["replicate"] % 4 == 3:
                y.iloc[0] = np.nan
            fit = tree.pcm.fit_discrete_ctmc(y.iloc[::-1], nstates=2, model=model)
            record.update(
                converged=fit.converged,
                boundary=fit.boundary,
                message=fit.optimizer_message,
                estimates={
                    "q01": fit.qmatrix.loc["absent", "present"] * units,
                    "q10": fit.qmatrix.loc["present", "absent"] * units,
                },
                truth={"q01": 0.7, "q10": 1.1 if model == "ARD" else 0.7},
            )
        elif suite == "threshold":
            from validation.pcm_inference.threshold_validation import threshold_task

            record.update(threshold_task(tree, units, model, rng, streams[2], task))
        elif suite == "multivariate":
            from validation.pcm_inference.multivariate_validation import (
                multivariate_task,
            )

            record.update(multivariate_task(tree, units, model, rng, streams[2], task))
        elif suite == "correlated":
            from validation.pcm_inference.correlated_validation import correlated_task

            record.update(correlated_task(tree, units, model, rng, streams[2], task))
        elif suite == "regime":
            from validation.pcm_inference.character_validation import regime_task

            record.update(regime_task(tree, units, model, rng, streams[2]))
        elif suite == "hidden":
            from validation.pcm_inference.character_validation import hidden_task

            record.update(hidden_task(tree, units, model, rng, streams[2]))
        elif suite == "anova":
            # Independent path-incidence Gaussian generator, not simulate_pgls_trait.
            V = path_covariance(tree)
            V /= np.max(np.diag(V))
            true_lambda = [0.0, 0.5, 1.0][(task["replicate"] // 4) % 3]
            grouped = (task["replicate"] // 4) % 2 == 1
            group = np.arange(n) * 3 // n
            if not grouped:
                group = rng.permutation(group)
            x = rng.normal(size=n)
            effect = model.endswith("_effect")
            mu = 0.2 + 0.3 * x + (0.7 * (group == 1) - 0.5 * (group == 2)) * effect
            se = np.linspace(0.1, 0.4, n) if model.startswith("error") else np.zeros(n)
            C = 0.7 * (
                true_lambda * V + (1 - true_lambda) * np.diag(np.diag(V))
            ) + np.diag(se**2)
            y = rng.multivariate_normal(mu, C)
            data = pd.DataFrame(
                dict(y=y, x=x, group=group.astype(str)), index=tree.get_tip_labels()
            )
            estimate_lambda = model.startswith(("estimated", "error"))
            method = "f" if model.startswith("fixed") else "bootstrap"
            nsims = 99 if n == 24 else 499
            fit = tree.pcm.pgls_anova(
                "y ~ C(group) + x",
                data=data,
                reduced_formula="y ~ x",
                method=method,
                lambda_=None if estimate_lambda else true_lambda,
                y_stderr=pd.Series(se, index=data.index),
                nsims=nsims,
                seed=streams[2],
            )
            row = fit.table.iloc[0]
            diag = fit.diagnostics.iloc[0]
            record.update(
                converged=row.status == "ok",
                status=row.status,
                grouping="clade_associated" if grouped else "dispersed",
                null_hypothesis=not effect,
                true_lambda=true_lambda,
                boundary=fit.full_fit.lambda_ <= 1e-5
                or fit.full_fit.lambda_ >= fit.full_fit.lambda_bounds[1] - 1e-5,
                estimates={"pvalue": float(row.pvalue)},
                statistic=float(row.statistic),
                method=row.method,
                lambda_full=fit.full_fit.lambda_,
                lambda_null=float(diag.lambda_null),
                nsims=int(diag.nsims),
                bootstrap_failed=int(diag.failed),
                mc_se=float(diag.mc_se),
                bootstrap_failures=fit.bootstrap_failures.to_dict("records"),
            )
        else:
            x = rng.normal(size=n)
            data = pd.DataFrame({"x": x}, index=tree.get_tip_labels())
            link = "logit" if model in {"beta", "binomial"} else "log"
            params = {
                "negative_binomial": {"alpha": 0.5},
                "gamma": {"dispersion": 0.4},
                "beta": {"phi": 10.0},
            }.get(model)
            latent_variance = 0.0 if (task["replicate"] // 4) % 2 == 0 else 0.5
            y = tree.pcm.simulate_pglm_trait(
                "y~x",
                data=data,
                betas={"Intercept": 0.3, "x": 0.8},
                family=model,
                link=link,
                family_params=params,
                sigma2=latent_variance,
                lambda_=0.6,
                seed=streams[2],
            )
            data["y"] = y
            fit = tree.pcm.pglm(
                "y~x",
                data=data,
                family=model,
                link=link,
                family_params=params,
                lambda_=0.6,
                max_iter=100,
            )
            record.update(
                converged=fit.converged,
                boundary=False,
                message=fit.optimizer_message,
                latent_variance=latent_variance,
                estimates={
                    "intercept": fit.params.iloc[0],
                    "slope": fit.params.iloc[1],
                },
                truth={"intercept": 0.3, "slope": 0.8},
                standard_errors={
                    "intercept": fit.bse.iloc[0],
                    "slope": fit.bse.iloc[1],
                },
            )
    except Exception as exc:
        record.update(error=f"{type(exc).__name__}: {exc}")
    record["seconds"] = time.perf_counter() - start
    write_json(path, record)
    return "fit"


def score(tasks, config, source):
    """Read saved tasks only and report every failure and recovery diagnostic."""
    missing = [task["id"] for task in tasks if not Path(task["path"]).exists()]
    if missing:
        raise RuntimeError(f"{len(missing)} fit tasks missing; run --stage fit first.")
    records = [json.loads(Path(task["path"]).read_text()) for task in tasks]
    summaries = {}
    for record in records:
        task = record["task"]
        key = f"{task['suite']}/{task['model']}"
        if task["suite"] == "pglm":
            key += f"/latent_variance={record.get('latent_variance','failed')}"
        summaries.setdefault(key, []).append(record)
    output = {}
    for key, group in summaries.items():
        entry = {
            "n": len(group),
            "failures": sum("error" in r for r in group),
            "convergence_fraction": float(np.mean([r["converged"] for r in group])),
            "boundary_fraction": float(
                np.mean([r.get("boundary", False) for r in group])
            ),
            "seconds_total": sum(r["seconds"] for r in group),
            "parameters": {},
        }
        for parameter in sorted({p for r in group for p in r["estimates"]}):
            usable = [r for r in group if r["estimates"].get(parameter) is not None]
            values = np.array([r["estimates"][parameter] for r in usable])
            metrics = {"n_finite": len(usable), "median": float(np.median(values))}
            comparable = [r for r in usable if parameter in r["truth"]]
            if comparable:
                errors = np.array(
                    [
                        r["estimates"][parameter] - r["truth"][parameter]
                        for r in comparable
                    ]
                )
                metrics.update(
                    bias=float(np.mean(errors)), rmse=float(np.sqrt(np.mean(errors**2)))
                )
                covered = [
                    abs(r["estimates"][parameter] - r["truth"][parameter])
                    <= 1.96 * r["standard_errors"][parameter]
                    for r in comparable
                    if r["standard_errors"].get(parameter) is not None
                ]
                if covered:
                    metrics["wald_95_coverage"] = float(np.mean(covered))
                    metrics["coverage_n"] = len(covered)
            entry["parameters"][parameter] = metrics
        if key.startswith("threshold/"):
            from validation.pcm_inference.threshold_validation import score_threshold

            entry["threshold_diagnostics"] = score_threshold(group)
        if key.startswith("multivariate/"):
            from validation.pcm_inference.multivariate_validation import (
                score_multivariate,
            )

            entry["multivariate_diagnostics"] = score_multivariate(group)
        if key.startswith("correlated/"):
            from validation.pcm_inference.correlated_validation import score_correlated

            entry["correlated_diagnostics"] = score_correlated(group)
        if key.startswith("regime/"):
            from validation.pcm_inference.character_validation import (
                score_ancestral_intervals,
            )

            entry["ancestral_intervals"] = score_ancestral_intervals(group)
        if key.startswith("hidden/"):
            from validation.pcm_inference.character_validation import (
                score_ancestral_probabilities,
            )

            entry["ancestral_probabilities"] = score_ancestral_probabilities(group)
        if key.startswith("anova/"):
            from scipy.stats import binomtest

            entry["bootstrap_failed_total"] = sum(
                r.get("bootstrap_failed", 0) for r in group
            )
            entry["bootstrap_failure_messages"] = sorted(
                {f["message"] for r in group for f in r.get("bootstrap_failures", [])}
            )
            entry["calibration"] = {}
            for grouping in ["all", "dispersed", "clade_associated"]:
                subset = [
                    r
                    for r in group
                    if grouping == "all" or r.get("grouping") == grouping
                ]
                valid = [r for r in subset if r["estimates"].get("pvalue") is not None]
                rejected = sum(r["estimates"]["pvalue"] < 0.05 for r in valid)
                values = dict(
                    n=len(subset),
                    n_available=len(valid),
                    rejected=rejected,
                    unavailable=len(subset) - len(valid),
                )
                if valid:
                    ci = binomtest(rejected, len(valid)).proportion_ci()
                    values.update(
                        rejection_fraction=rejected / len(valid),
                        interval_95=[ci.low, ci.high],
                    )
                entry["calibration"][grouping] = values
        entry["errors"] = sorted({r["error"] for r in group if "error" in r})
        output[key] = entry
    return dict(
        config=config,
        provenance=source,
        kind=(
            "exact numerical correctness gates"
            if all(task["suite"] == "exact" for task in tasks)
            else "empirical diagnostics; not exact correctness gates"
        ),
        failed_tasks=[
            dict(id=r["task"]["id"], error=r["error"]) for r in records if "error" in r
        ],
        summaries=output,
    )


def main():
    """Run requested fit/score stages with deterministic per-task cache keys."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", nargs="+", choices=["all", *SUITES], default=["all"])
    parser.add_argument("--mode", choices=["quick", "confirmation"], default="quick")
    parser.add_argument("--stage", choices=["fit", "score", "all"], default="all")
    parser.add_argument("--ncores", type=int, default=1)
    parser.add_argument("--seed", type=int, default=20260912)
    parser.add_argument("--cache", type=Path, default=HERE / "cache-v1")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.ncores < 1 or args.seed < 0:
        parser.error("ncores must be positive and seed nonnegative")
    suites = list(SUITES) if "all" in args.suite else sorted(set(args.suite))
    repetitions, ntips = (8, 24) if args.mode == "quick" else (64, 64)
    config = dict(
        mode=args.mode,
        suites=suites,
        seed=args.seed,
        repetitions=repetitions,
        ntips=ntips,
    )
    if "threshold" in suites:
        from validation.pcm_inference.threshold_validation import SAMPLING

        config["threshold_sampling"] = SAMPLING[args.mode]
    source = provenance()
    tasks = []
    for suite in suites:
        for model in SUITES[suite]:
            for replicate in range(1 if suite == "exact" else repetitions):
                identity = f"{suite}/{model}/{replicate}"
                seed = int.from_bytes(
                    hashlib.sha256(f"{args.seed}/{identity}".encode()).digest()[:8],
                    "little",
                )
                task = dict(
                    id=identity,
                    suite=suite,
                    model=model,
                    replicate=replicate,
                    ntips=ntips,
                    seed=seed,
                    provenance=source,
                )
                if suite == "threshold":
                    task["threshold_sampling"] = config["threshold_sampling"]
                key = hashlib.sha256(
                    json.dumps(task, sort_keys=True).encode()
                ).hexdigest()
                task["path"] = str(args.cache.resolve() / f"{key}.json")
                tasks.append(task)
    if args.stage in {"fit", "all"}:
        with ProcessPoolExecutor(max_workers=args.ncores) as pool:
            futures = [pool.submit(fit_task, task) for task in tasks]
            for i, future in enumerate(as_completed(futures), 1):
                state = future.result()
                if i % 20 == 0 or i == len(tasks):
                    print(f"{i}/{len(tasks)} tasks complete ({state})", flush=True)
    if args.stage in {"score", "all"}:
        result = score(tasks, config, source)
        result["git_commit"] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip()
        path = args.output or HERE / f"results-{args.mode}.json"
        write_json(path, result)
        print(f"Scored {len(tasks)} saved tasks: {path}", flush=True)
        if result["failed_tasks"]:
            print(
                f"{len(result['failed_tasks'])} task errors retained for inspection",
                flush=True,
            )
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
