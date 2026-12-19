"""Independent repeated-sampling study for the multivariate PGLS milestone.

Run from the repository root with BLAS threads limited to one. This generator
builds covariance from edge incidences and never calls the production simulator
or production covariance builder. All outcomes are retained in the output JSON.
"""

import argparse
import json
import platform
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_distribution

import toytree

ROOT = Path(__file__).resolve().parent
MANIFEST = json.loads((ROOT / "manifest.json").read_text())


def independent_kernel(tree):
    """Calculate shared branch covariance directly from edge incidences."""
    edges = np.zeros((tree.ntips, tree.nnodes - 1))
    for tip in tree[: tree.ntips]:
        node = tip
        while node.up is not None:
            edges[tip.idx, node.idx] = np.sqrt(node.dist)
            node = node.up
    kernel = edges @ edges.T
    return kernel / np.diag(kernel).max()


def generate(seed, scenario):
    """Generate fixed-truth Gaussian data without any production simulator."""
    rng = np.random.default_rng(seed)
    tree = toytree.rtree.unittree(MANIFEST["n_species"], seed=int(seed))
    kernel = independent_kernel(tree)
    lam = MANIFEST["generating_lambda"]
    c = lam * kernel + (1 - lam) * np.diag(np.diag(kernel))
    sigma = np.array(MANIFEST["generating_sigma"])
    x = np.linalg.cholesky(c) @ rng.normal(size=tree.ntips)
    effect = np.array([0.0, 0.0]) if "null" in scenario else np.array([0.8, -0.6])
    y = [0.2, -0.1] + x[:, None] * effect
    y += (
        np.linalg.cholesky(c)
        @ rng.normal(size=(tree.ntips, 2))
        @ np.linalg.cholesky(sigma).T
    )
    error = None
    if scenario == "known_error":
        blocks = np.array(
            [
                np.array([[0.05, 0.02], [0.02, 0.08]]) * v
                for v in rng.uniform(0.5, 2, tree.ntips)
            ]
        )
        for idx in range(tree.ntips):
            y[idx] += np.linalg.cholesky(blocks[idx]) @ rng.normal(size=2)
        error = dict(zip(tree.get_tip_labels(), blocks))
    data = pd.DataFrame(
        {"tf": x, "a": y[:, 0], "b": y[:, 1]}, index=tree.get_tip_labels()
    )
    return tree, data, effect, error


def run_one(task):
    """Retain one independent outer dataset, including all inner failures."""
    scenario, seed, nboot = task
    start = time.perf_counter()
    record = dict(scenario=scenario, seed=int(seed), success=False)
    try:
        tree, data, truth, error = generate(seed, scenario)
        fixed = (
            MANIFEST["generating_lambda"]
            if scenario.startswith("fixed") or scenario == "known_error"
            else None
        )
        fit = tree.pcm.pgls_multivariate(
            ["a", "b"],
            "~ tf",
            data,
            lambda_=fixed,
            error_cov=error,
        )
        record.update(
            success=fit.converged,
            message=fit.optimizer_message,
            lambda_=fit.lambda_,
            coefficients=fit.params.to_numpy().tolist(),
            sigma=fit.sigma.to_numpy().tolist(),
            diagnostics=fit.diagnostics,
        )
        intervals = fit.conf_int().loc["tf"]
        record["covered"] = (
            (intervals.lower.to_numpy() <= truth)
            & (truth <= intervals.upper.to_numpy())
        ).tolist()
        record["bias"] = (fit.params.loc["tf"].to_numpy() - truth).tolist()
        if "null" in scenario and fit.converged:
            test = fit.test_terms("tf", nrep=nboot, seed=int(seed) + 1)
            record.update(
                test_complete=test.complete,
                pvalue=test.pvalue,
                inner_failures=int((~test.replicates.success).sum()),
            )
            if not test.complete:
                record["failed_inner_records"] = test.replicates.loc[
                    ~test.replicates.success
                ].to_dict("records")
    except Exception as exc:  # Study records deliberately preserve every failure.
        record.update(success=False, error=f"{type(exc).__name__}: {exc}")
    record["seconds"] = time.perf_counter() - start
    return record


def binomial_interval(successes, total):
    """Exact two-sided 95% binomial interval for Monte Carlo uncertainty."""
    return [
        0.0
        if successes == 0
        else float(beta_distribution.ppf(0.025, successes, total - successes + 1)),
        1.0
        if successes == total
        else float(beta_distribution.ppf(0.975, successes + 1, total - successes)),
    ]


def summarize(records):
    """Keep scenario-specific error, coverage and computation summaries."""
    successful = [r for r in records if r["success"]]
    summary = dict(total=len(records), failures=len(records) - len(successful))
    if successful:
        bias = np.array([r["bias"] for r in successful])
        count = np.array([r["covered"] for r in successful]).sum(axis=0)
        summary.update(
            bias=bias.mean(axis=0).tolist(),
            rmse=np.sqrt((bias**2).mean(axis=0)).tolist(),
            coverage=(count / len(successful)).tolist(),
            coverage_binomial_intervals=[
                binomial_interval(int(x), len(successful)) for x in count
            ],
            lambda_boundary_fraction=float(
                np.mean([r["diagnostics"]["lambda_boundary"] for r in successful])
            ),
        )
    tests = [r for r in successful if r.get("test_complete")]
    if tests:
        rejections = sum(r["pvalue"] <= MANIFEST["nominal_alpha"] for r in tests)
        interval = binomial_interval(rejections, len(tests))
        target = MANIFEST["false_positive_equivalence_range"]
        gate = (
            len(tests) >= MANIFEST["outer_replicates"]
            and len(tests) == len(records)
            and interval[0] >= target[0]
            and interval[1] <= target[1]
        )
        summary.update(
            complete_tests=len(tests),
            false_positive_rate=rejections / len(tests),
            false_positive_binomial_interval=interval,
            joint_test_gate=bool(gate),
        )
    summary["total_seconds"] = sum(r["seconds"] for r in records)
    return summary


def main():
    """Run a reproducible scenario and write complete records atomically."""
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "scenario", choices=MANIFEST["primary_scenarios"] + MANIFEST["pilot_scenarios"]
    )
    parser.add_argument("--replicates", type=int)
    parser.add_argument("--bootstrap", type=int)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    pilot = args.scenario in MANIFEST["pilot_scenarios"]
    nrep = (
        args.replicates or MANIFEST["pilot_replicates" if pilot else "outer_replicates"]
    )
    nboot = (
        args.bootstrap
        or MANIFEST["pilot_bootstrap_replicates" if pilot else "bootstrap_replicates"]
    )
    scenarios = MANIFEST["primary_scenarios"] + MANIFEST["pilot_scenarios"]
    seeds = np.random.SeedSequence(
        [MANIFEST["seed"], scenarios.index(args.scenario)]
    ).generate_state(nrep)
    tasks = [(args.scenario, int(seed), nboot) for seed in seeds]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(run_one, tasks))
    report = dict(
        manifest=MANIFEST,
        scenario=args.scenario,
        nrep=nrep,
        nboot=nboot,
        python=platform.python_version(),
        numpy=np.__version__,
        revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip(),
        working_changes=subprocess.check_output(
            ["git", "status", "--short"], text=True
        ),
        summary=summarize(records),
        records=records,
    )
    output = args.output or ROOT / f"results-{args.scenario}.json"
    temporary = output.with_suffix(".tmp")
    temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    temporary.replace(output)
    print(json.dumps(report["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
