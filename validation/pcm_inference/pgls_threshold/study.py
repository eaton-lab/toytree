"""Independent repeated-sampling study with atomic per-trial checkpoints.

Run from the repository root with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python validation/pcm_inference/pgls_threshold/study.py --workers 4
"""

import argparse
import hashlib
import json
import multiprocessing
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

import toytree

ROOT = Path(__file__).resolve().parent
MANIFEST = json.loads((ROOT / "manifest.json").read_text())


def branch_kernel(tree):
    """Build covariance directly from shared ancestral branch incidences."""
    a = np.zeros((tree.ntips, tree.nnodes - 1))
    for tip in tree[: tree.ntips]:
        node = tip
        while node.up is not None:
            a[tip.idx, node.idx] = np.sqrt(node.dist)
            node = node.up
    k = a @ a.T
    return k / np.diag(k).max()


def trial(scenario, index):
    """Generate independently, then fit and repeat the full bootstrap search."""
    start = time.monotonic()
    spec = MANIFEST["scenarios"][scenario]
    scenario_id = list(MANIFEST["scenarios"]).index(scenario)
    seeds = np.random.SeedSequence([MANIFEST["seed"], scenario_id, index]).spawn(3)
    rng = np.random.default_rng(seeds[0])
    bootstrap_seed = int(np.random.default_rng(seeds[2]).integers(2**32))
    n = spec["ntips"]
    tree = toytree.rtree.unittree(n, seed=int(rng.integers(2**31)))
    k = branch_kernel(tree)
    z = rng.normal(size=n)
    mode = spec["generating"]
    if mode == "phylo_linear":
        z = np.linalg.cholesky(k) @ z
    elif mode == "clade_linear":
        candidates = [node for node in tree if 5 <= len(node.get_leaves()) <= n - 5]
        node = min(candidates, key=lambda node: abs(len(node.get_leaves()) - n / 2))
        z = 0.1 * z + 3 * np.isin(np.arange(n), [i.idx for i in node.get_leaves()])
    z = (z - z.mean()) / z.std()
    cutoff = 0.0 if mode != "asymmetric_step" else float(np.sort(z)[-9:-7].mean())
    driver = z
    if mode == "null":
        driver = np.zeros(n)
    if mode in {"step", "asymmetric_step"}:
        driver = 2 * (z > cutoff)
    if mode == "sigmoid":
        driver = 2 / (1 + np.exp(-5 * z))
    predictor = z + rng.normal(scale=0.7, size=n) if mode == "noisy_linear" else z
    c = 0.7 * k + 0.3 * np.diag(np.diag(k))
    sigma = np.array([[0.3, 0.08], [0.08, 0.25]])
    errors = np.random.default_rng(seeds[1]).normal(size=(n, 2))
    y = (
        [0.3, -0.2]
        + driver[:, None] * [1.0, -0.8]
        + np.linalg.cholesky(c) @ errors @ np.linalg.cholesky(sigma).T
    )
    data = pd.DataFrame(
        dict(t=predictor, a=y[:, 0], b=y[:, 1]), index=tree.get_tip_labels()
    )
    record = dict(scenario=scenario, trial=index, success=False, error="")
    try:
        fit = tree.pcm.pgls_threshold(
            ["a", "b"], "t", data=data, lambda_=spec["lambda_fit"]
        )
        comparison = fit.compare_linear(
            nrep=MANIFEST["bootstrap_replicates"], seed=bootstrap_seed
        )
        record.update(
            success=comparison.complete,
            pvalue=comparison.pvalue,
            statistic=fit.statistic,
            failed_bootstraps=int((~comparison.replicates.success).sum()),
            failed_candidates=int((~comparison.partitions.success).sum())
            if len(comparison.partitions)
            else None,
            partition_count=len(fit.profile),
            interval=list(fit.threshold_interval),
            one_clade=fit.diagnostics["one_clade_separation"],
            step_lambda=float(fit.model_comparison.loc["step", "lambda_"]),
            linear_lambda=float(fit.model_comparison.loc["continuous", "lambda_"]),
            bootstrap_errors=comparison.replicates.loc[
                ~comparison.replicates.success, ["replicate", "error"]
            ].to_dict("records"),
        )
        if mode in {"step", "asymmetric_step"}:
            record.update(
                true_cutoff=cutoff,
                exact_partition=bool(np.array_equal(fit.groups, z > cutoff)),
                allocation_accuracy=float(
                    np.mean(fit.groups.to_numpy() == (z > cutoff))
                ),
            )
    except Exception as exc:  # Retain the denominator for any failure, then report.
        record["error"] = f"{type(exc).__name__}: {exc}"
    record["seconds"] = time.monotonic() - start
    return record


def summarize(records):
    """Separate null-size checks, power, misspecification, and failures."""
    summary = {}
    excess = []
    for name, spec in MANIFEST["scenarios"].items():
        rows = [r for r in records if r["scenario"] == name]
        good = [r for r in rows if r["success"]]
        rejected = sum(bool(r["pvalue"] <= MANIFEST["alpha"]) for r in good)
        row = dict(
            planned=spec["trials"],
            attempted=len(rows),
            completed=len(good),
            failed=len(rows) - len(good),
            role=spec["role"],
            rejections=rejected,
        )
        if good:
            test = binomtest(rejected, len(good), 0.05)
            ci = test.proportion_ci()
            row.update(
                rejection_rate=rejected / len(good),
                exact_95_interval=[ci.low, ci.high],
                one_clade_fraction=sum(r["one_clade"] for r in good) / len(good),
            )
            if spec["role"] == "matched_null":
                excess.append(
                    (
                        name,
                        binomtest(
                            rejected, len(good), 0.05, alternative="greater"
                        ).pvalue,
                    )
                )
            if spec["role"] == "power_and_recovery":
                row["exact_partition_fraction"] = sum(
                    r["exact_partition"] for r in good
                ) / len(good)
                row["mean_allocation_accuracy"] = float(
                    np.mean([r["allocation_accuracy"] for r in good])
                )
        summary[name] = row
    previous = 0
    for i, (name, pvalue) in enumerate(sorted(excess, key=lambda x: x[1])):
        adjusted = min(1.0, max(previous, (len(excess) - i) * pvalue))
        previous = adjusted
        summary[name]["holm_excess_pvalue"] = adjusted
    return summary


def run_task(task):
    """Unpack one independent trial in a spawn worker."""
    return trial(*task)


def main():
    """Resume identical studies, saving every completed fit atomically."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", type=Path, default=ROOT / "results.json")
    args = parser.parse_args()
    output = args.output
    source = Path(toytree.__file__).parent / "pcm/src/regression/pgls_threshold.py"
    hashes = {
        str(path.name): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in [ROOT / "manifest.json", ROOT / "study.py", source]
    }
    saved = (
        json.loads(output.read_text())
        if output.exists()
        else dict(hashes=hashes, records=[])
    )
    if saved["hashes"] != hashes:
        raise RuntimeError(
            "Source or manifest changed; preserve the old record "
            "before starting a new study."
        )
    records = saved["records"]
    done = {(r["scenario"], r["trial"]) for r in records}
    tasks = [
        (name, i)
        for name, spec in MANIFEST["scenarios"].items()
        for i in range(spec["trials"])
        if (name, i) not in done
    ]
    with multiprocessing.get_context("spawn").Pool(args.workers) as pool:
        for record in pool.imap_unordered(run_task, tasks):
            records.append(record)
            saved.update(
                records=sorted(records, key=lambda r: (r["scenario"], r["trial"])),
                summary=summarize(records),
            )
            temp = output.with_suffix(".tmp")
            temp.write_text(json.dumps(saved, indent=2, allow_nan=False) + "\n")
            temp.replace(output)
            if len(records) % 20 == 0:
                print(
                    f'{len(records)}/800 trials saved; failures: '
                    f'{sum(not r["success"] for r in records)}',
                    flush=True,
                )
    print(json.dumps(saved["summary"], indent=2))


if __name__ == "__main__":
    main()
