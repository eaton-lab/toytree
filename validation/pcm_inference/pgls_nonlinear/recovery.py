"""Independent fixed-truth recovery and one-factor sensitivity batches.

This complements SBC: fixed-truth interval coverage is not prior-predictive rank
calibration. Use a new output directory after changing sources or settings.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import binomtest

import toytree
from .study import MANIFEST, ROOT, kernel, source_hashes, write


def generate(index, shape, cutoffs, settings):
    """Generate population and independent specimen states without fitted helpers."""
    rng = np.random.default_rng(np.random.SeedSequence([MANIFEST["seed"], 700, index]))
    n, reps = settings["ntips"], settings["replicates"]
    tree = toytree.rtree.unittree(n, seed=int(rng.integers(2**31)))
    K = kernel(tree)
    Z = np.linalg.cholesky(K) @ rng.normal(size=n)
    sampling = settings["predictor_sampling"]
    first_clade = [node.idx for node in tree.treenode.children[0].iter_leaves()]
    if sampling == "near_cutoff":
        Z = 0.2 + 0.25 * Z
    elif sampling == "one_clade":
        Z = 0.7 + 0.1 * Z
        Z[first_clade] -= 1.4
    elif sampling == "shifted_process":
        Z[first_clade] += 1.3
    lam, rho = settings["lambda"], settings["response_correlation"]
    sd = np.array([0.4, 0.5])
    S = np.outer(sd, sd) * np.array([[1, rho], [rho, 1]])
    C = lam * K + (1 - lam) * np.diag(K.diagonal())
    beta = np.array([[0.2, -0.1], [1.8, -1.8 * settings["jump_ratio"]]])
    tau = np.array([0.2] if cutoffs == "shared" else [-0.5, 0.6])
    width = np.asarray(settings["widths"])
    driver = Z[:, None]
    if shape == "step":
        driver = (Z[:, None] > tau).astype(float)
    elif shape == "sigmoid":
        driver = expit(2 * np.log(9) * (Z[:, None] - tau) / width)
    Y = (
        beta[0]
        + driver * beta[1]
        + np.linalg.cholesky(C) @ rng.normal(size=(n, 2)) @ np.linalg.cholesky(S).T
    )
    pooling = settings["pooling"]
    sx = settings["expression_sd"] * np.exp(pooling * rng.normal(size=n))
    sy = 0.2 * np.exp(pooling * rng.normal(size=(n, 2)))
    R = sy[:, :, None] * np.array([[1, 0.25], [0.25, 1]]) * sy[:, None, :]
    rna, chem = [], []
    for i, species in enumerate(tree.get_tip_labels()):
        for j in range(reps):
            rna.append(
                dict(
                    species=species,
                    sample=f"rna-{i}-{j}",
                    x=Z[i] + sx[i] * rng.normal(),
                )
            )
            value = Y[i] + np.linalg.cholesky(R[i]) @ rng.normal(size=2)
            chem.append(
                dict(species=species, sample=f"chem-{i}-{j}", a=value[0], b=value[1])
            )
    observations = {"rna": pd.DataFrame(rna), "chem": pd.DataFrame(chem)}
    for assay, names in [("rna", ["x"]), ("chem", ["a", "b"])]:
        frame = observations[assay]
        frame[names] = frame[names].mask(
            rng.uniform(size=(len(frame), len(names))) < settings["missing_fraction"]
        )
    spec = {
        "rna": dict(traits=["x"], pooling=pooling),
        "chem": dict(traits=["a", "b"], covariance="correlated", pooling=pooling),
    }
    truth = dict(
        beta=beta,
        residual_cov=S,
        lambda_=np.array(lam),
        population=np.column_stack([Z, Y]),
        cutoff=tau,
        width=width,
        cutoff_difference=np.array(tau[-1] - tau[0]),
    )
    return tree, observations, spec, truth


def recovery_metrics(fit, truth):
    """Record coverage/bias without treating an unconverged interval as validated."""
    rows = []
    for block in [
        "beta",
        "residual_cov",
        "lambda_",
        "population",
        "cutoff",
        "cutoff_difference",
        "width",
    ]:
        if block not in fit.draws:
            continue
        draws = fit.draws[block]
        lower, upper = np.quantile(draws, [0.025, 0.975], axis=(0, 1))
        center = draws.mean(axis=(0, 1))
        target = truth[block]
        for index in np.ndindex(np.shape(target)):
            rows.append(
                dict(
                    block=block,
                    index=str(index),
                    truth=float(target[index]),
                    mean=float(center[index]),
                    bias=float(center[index] - target[index]),
                    lower=float(lower[index]),
                    upper=float(upper[index]),
                    covered=bool(lower[index] <= target[index] <= upper[index]),
                    converged=fit.converged,
                )
            )
    return pd.DataFrame(rows)


def run(index, args):
    manifest = json.loads((ROOT / "recovery_manifest.json").read_text())
    settings = {**manifest["baseline"], **manifest["scenarios"][args.scenario]}
    output = Path(args.output)
    path = output / f"{args.scenario}-{args.shape}-{args.cutoffs}-{index:05}.json"
    hashes = source_hashes()
    hashes["recovery.py"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    hashes["recovery_manifest.json"] = hashlib.sha256(
        (ROOT / "recovery_manifest.json").read_bytes()
    ).hexdigest()
    analysis = dict(
        shape=args.shape,
        cutoffs=args.cutoffs,
        cutoff_bounds=(-2, 2),
        width_prior=(args.width_median, 1),
        num_chains=2 if args.smoke else 4,
        warmup_steps=10 if args.smoke else 1000,
        num_samples=20 if args.smoke else 2000,
    )
    if path.exists():
        old = json.loads(path.read_text())
        if old["hashes"] != hashes or old["analysis"] != json.loads(
            json.dumps(analysis)
        ):
            raise RuntimeError(
                "Sources/settings changed; choose a new output directory."
            )
        if old.get("finished"):
            return
    record = dict(
        index=index,
        scenario=args.scenario,
        settings=settings,
        analysis=analysis,
        hashes=hashes,
        seed=[MANIFEST["seed"], 700, index],
        stage="smoke" if args.smoke else "fixed-truth recovery",
        finished=False,
        complete=False,
        converged=False,
        error=None,
    )
    write(path, record)
    start = time.monotonic()
    try:
        tree, obs, spec, truth = generate(index, args.shape, args.cutoffs, settings)
        fit = tree.pcm.pgls_nonlinear_hierarchical(
            ["a", "b"],
            "x",
            obs,
            assay_spec=spec,
            seed=MANIFEST["seed"] + 80000 + index,
            checkpoint_path=path.with_suffix(".pkl"),
            resume=True,
            **analysis,
        )
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            failures=fit.failures.to_dict("records"),
        )
        fit.diagnostics.to_csv(path.with_suffix(".diagnostics.csv"), index=False)
        if fit.draws:
            recovery_metrics(fit, truth).to_csv(
                path.with_suffix(".recovery.csv"), index=False
            )
            if "above" in fit.draws:
                probability = fit.draws["above"].mean(axis=(0, 1))
                true_allocation = truth["population"][:, :1] > truth["cutoff"]
                record["allocation_brier"] = float(
                    np.mean((probability - true_allocation) ** 2)
                )
        # This is explicitly a naive-mean baseline, not a cutoff credible interval.
        means = (
            obs["rna"]
            .groupby("species")[["x"]]
            .mean()
            .join(obs["chem"].groupby("species")[["a", "b"]].mean())
        )
        if args.shape != "linear":
            naive = tree.pcm.pgls_threshold(
                ["a", "b"],
                "x",
                data=means,
                cutoffs=args.cutoffs,
                lambda_=settings["lambda"],
            )
            record["naive_cutoff_equivalence_interval"] = np.asarray(
                naive.threshold_interval
            ).tolist()
        if args.predictive:
            from .examples import clade_folds

            models = {
                "linear": dict(shape="linear"),
                "shared step": dict(
                    shape="step", cutoffs="shared", cutoff_bounds=(-2, 2)
                ),
                "separate steps": dict(
                    shape="step", cutoffs="response_specific", cutoff_bounds=(-2, 2)
                ),
                "sigmoid": dict(
                    shape="sigmoid",
                    cutoffs="shared",
                    cutoff_bounds=(-2, 2),
                    width_prior=(args.width_median, 1),
                ),
            }
            cv = tree.pcm.cross_validate_pgls_nonlinear(
                ["a", "b"],
                "x",
                obs,
                assay_spec=spec,
                models=models,
                folds=clade_folds(tree),
                standardization="training",
                seed=MANIFEST["seed"] + 90000 + index,
                num_chains=analysis["num_chains"],
                warmup_steps=analysis["warmup_steps"],
                num_samples=analysis["num_samples"],
            )
            cv.scores.to_csv(path.with_suffix(".scores.csv"), index=False)
            cv.differences.to_csv(path.with_suffix(".differences.csv"), index=False)
            record["predictive_failures"] = cv.failures.to_dict("records")
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record.update(finished=True, seconds=time.monotonic() - start)
    write(path, record)


def report(output):
    """Keep attempted denominators and separate unconverged recovery summaries."""
    output = Path(output)
    attempts = [
        (path, json.loads(path.read_text()))
        for path in output.glob("*.json")
        if path.name != "recovery-report.json"
    ]
    rows = []
    for path, record in attempts:
        metrics = path.with_suffix(".recovery.csv")
        if not metrics.exists():
            continue
        frame = pd.read_csv(metrics)
        frame["dataset"] = record["index"]
        frame["scenario"] = record["scenario"]
        frame["source_version"] = hashlib.sha256(
            json.dumps(record["hashes"], sort_keys=True).encode()
        ).hexdigest()
        frame["analysis"] = json.dumps(record["analysis"], sort_keys=True)
        frame["stage"] = record["stage"]
        rows.append(frame)
    summaries = []
    if rows:
        all_values = pd.concat(rows, ignore_index=True)
        keys = ["scenario", "source_version", "analysis", "stage", "block", "index"]
        for key, group in all_values.groupby(keys):
            for label, subset in [
                ("all completed (diagnostic)", group),
                ("converged subset", group[group.converged]),
            ]:
                if not len(subset):
                    continue
                coverage = binomtest(
                    int(subset.covered.sum()), len(subset)
                ).proportion_ci()
                summaries.append(
                    dict(
                        zip(keys, key),
                        subset=label,
                        datasets=len(subset),
                        coverage=float(subset.covered.mean()),
                        coverage_lower=float(coverage.low),
                        coverage_upper=float(coverage.high),
                        bias=float(subset.bias.mean()),
                        rmse=float(np.sqrt(np.mean(subset.bias**2))),
                    )
                )
    pd.DataFrame(summaries).to_csv(output / "recovery-summary.csv", index=False)
    result = dict(
        attempted=len(attempts),
        finished=sum(r["finished"] for _, r in attempts),
        posterior_complete=sum(r["complete"] for _, r in attempts),
        converged=sum(r["converged"] for _, r in attempts),
        errors=sum(r["error"] is not None for _, r in attempts),
        calibration_claim=False,
        note="Coverage summaries never pool source versions or analysis settings. Converged-subset coverage alone cannot validate a procedure with failed attempts.",
    )
    write(output / "recovery-report.json", result)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scenario", default="baseline")
    parser.add_argument(
        "--shape", choices=["linear", "step", "sigmoid"], default="step"
    )
    parser.add_argument(
        "--cutoffs", choices=["shared", "response_specific"], default="shared"
    )
    parser.add_argument("--width-median", type=float, default=1)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=1)
    parser.add_argument("--output", required=True)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--predictive", action="store_true")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    if args.report:
        print(json.dumps(report(args.output), indent=2))
        return
    for index in range(args.start, args.start + args.count):
        run(index, args)
    report(args.output)


if __name__ == "__main__":
    main()
