"""Independent generation, checkpointed fitting, and explicit release gates.

Run with one numerical-library thread per worker. A smoke run is NOT a pilot.
Every attempt is written before fitting and then atomically completed; unfinished
attempts remain visible. Reruns resume identical dataset/analysis seeds.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

import toytree

ROOT = Path(__file__).resolve().parent
MANIFEST = json.loads((ROOT / "manifest.json").read_text())
REPO = ROOT.parents[2]


def source_hashes():
    paths = list((REPO / "toytree/pcm/src/regression").glob("*pgls*.py")) + [
        Path(__file__),
        ROOT / "manifest.json",
    ]
    return {
        str(p.relative_to(REPO)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in paths
    }


def write(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(
        json.dumps(
            record,
            indent=2,
            default=lambda v: v.item() if isinstance(v, np.generic) else v.tolist(),
            allow_nan=False,
        )
    )
    tmp.replace(path)


def kernel(tree):
    A = np.zeros((tree.ntips, tree.nnodes - 1))
    for tip in tree[: tree.ntips]:
        node = tip
        while node.up is not None:
            A[tip.idx, node.idx] = np.sqrt(node.dist)
            node = node.up
    K = A @ A.T
    return K / K.diagonal().max()


def generate(
    shape, index, *, prior=False, ntips=40, nrep=3, structure="shared", pooling=0.35
):
    """Independent Gaussian process and observation draws; no Toytree simulator."""
    family = ["linear", "step", "sigmoid"].index(shape)
    rng = np.random.default_rng(
        np.random.SeedSequence([MANIFEST["seed"], family, index, int(prior)])
    )
    tree = toytree.rtree.unittree(ntips, seed=int(rng.integers(2**31)))
    K = kernel(tree)
    beta = rng.normal(0, 1.5, (2, 2)) if prior else np.array([[0.2, -0.1], [1.8, -1.6]])
    mu = rng.normal(0, 1.5) if prior else 0.0
    zsd = abs(rng.normal()) if prior else 1.0
    sd = np.abs(rng.normal(size=2)) if prior else np.array([0.4, 0.5])
    rho = 2 * rng.beta(2, 2) - 1 if prior else 0.4
    S = np.outer(sd, sd) * np.array([[1, rho], [rho, 1]])
    lam = rng.uniform() if prior else 0.7
    C = lam * K + (1 - lam) * np.diag(K.diagonal())
    Z = mu + zsd * np.linalg.cholesky(K) @ rng.normal(size=ntips)
    tau = (
        rng.uniform(-2, 2, 1 if structure == "shared" else 2)
        if prior
        else np.array([0.2] if structure == "shared" else [-0.5, 0.6])
    )
    width = rng.lognormal(0, 1, 2) if prior else np.array([1.8, 2.2])
    driver = Z[:, None]
    if shape == "step":
        driver = (Z[:, None] > tau).astype(float)
    elif shape == "sigmoid":
        driver = 1 / (
            1 + np.exp(np.clip(-2 * np.log(9) * (Z[:, None] - tau) / width, -700, 700))
        )
    Y = (
        beta[0]
        + driver * beta[1]
        + np.linalg.cholesky(C) @ rng.normal(size=(ntips, 2)) @ np.linalg.cholesky(S).T
    )
    within_x = abs(rng.normal(0, 0.5)) if prior else 0.7
    within_sd = np.abs(rng.normal(0, 0.5, size=2)) if prior else np.array([0.2, 0.2])
    within_rho = 2 * rng.beta(2, 2) - 1 if prior else 0.25
    sx = within_x * np.exp(pooling * rng.normal(size=ntips))
    sy = within_sd * np.exp(pooling * rng.normal(size=(ntips, 2)))
    R = sy[:, :, None] * np.array([[1, within_rho], [within_rho, 1]]) * sy[:, None, :]
    rna = []
    chem = []
    for i, s in enumerate(tree.get_tip_labels()):
        for j in range(nrep):
            rna.append(
                dict(species=s, sample=f"rna-{s}-{j}", x=Z[i] + sx[i] * rng.normal())
            )
            value = Y[i] + np.linalg.cholesky(R[i]) @ rng.normal(size=2)
            chem.append(dict(species=s, sample=f"chem-{s}-{j}", a=value[0], b=value[1]))
    truth = dict(
        beta=beta,
        predictor_mean=np.array([mu]),
        predictor_cov=np.array([[zsd * zsd]]),
        residual_cov=S,
        lambda_=np.array(lam),
        population=np.column_stack([Z, Y]),
        cutoff=tau,
        width=width,
    )
    frame = pd.DataFrame(dict(x=Z, a=Y[:, 0], b=Y[:, 1]), index=tree.get_tip_labels())
    obs = {"rna": pd.DataFrame(rna), "chem": pd.DataFrame(chem)}
    spec = {
        "rna": dict(traits=["x"], pooling=pooling),
        "chem": dict(traits=["a", "b"], covariance="correlated", pooling=pooling),
    }
    return tree, frame, obs, spec, truth


def fit_fixed(tree, data, name):
    cfg = MANIFEST["frequentist"]
    kwargs = dict(data=data, lambda_=cfg["lambda_fit"])
    if name == "linear":
        # Construct the identical continuous null without a preliminary cutoff search.
        from toytree.pcm.src.regression.pgls_curve import _make_result
        from toytree.pcm.src.regression.pgls_threshold import _prepare_fixed_predictor

        d, z, s = _prepare_fixed_predictor(
            tree, ["a", "b"], "x", "~1", data, cfg["lambda_fit"], (0, 1), 1000
        )
        return _make_result(
            d, z, pd.DataFrame(), s, dict(shape="linear", cutoffs="shared")
        )
    kwargs["cutoffs"] = "response_specific" if name.endswith("separate") else "shared"
    if name.startswith("step"):
        return tree.pcm.pgls_threshold(["a", "b"], "x", **kwargs)
    return tree.pcm.pgls_sigmoid(
        ["a", "b"],
        "x",
        cutoff_bounds=cfg["cutoff_bounds"],
        width_bounds=cfg["width_bounds"],
        **kwargs,
    )


def fixed_trial(scenario, index, stage, nboot, output):
    path = output / f"{scenario}-{index:05}.json"
    hashes = source_hashes()
    if path.exists():
        previous = json.loads(path.read_text())
        if previous.get("finished") and previous["hashes"] == hashes:
            return
        if previous.get("finished"):
            raise RuntimeError(
                "Existing source hashes differ; choose a new output directory."
            )
    spec = MANIFEST["frequentist"]["scenarios"][scenario]
    record = dict(
        stage=stage,
        scenario=scenario,
        index=index,
        seed=[MANIFEST["seed"], index],
        hashes=hashes,
        finished=False,
        success=False,
        bootstrap=nboot,
        error=None,
        pvalue=None,
    )
    write(path, record)
    start = time.monotonic()
    try:
        tree, data, _, _, truth = generate(spec["truth"], index)
        null = fit_fixed(tree, data, spec["null"])
        alt = fit_fixed(tree, data, spec["alternative"])
        boot = toytree.pcm.compare_pgls_shapes(
            null, alt, nrep=nboot, seed=MANIFEST["seed"] + index + 50000
        )
        record.update(
            success=boot.complete,
            pvalue=boot.pvalue,
            statistic=boot.statistic,
            failed_replicates=int((~boot.replicates.success).sum()),
        )
        boot.replicates.to_csv(path.with_suffix(".csv"), index=False)
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record.update(finished=True, seconds=time.monotonic() - start)
    write(path, record)


def sbc_trial(family, index, output, smoke=False):
    cfg = MANIFEST["bayesian"]
    path = output / f"{family}-{index:05}.json"
    hashes = source_hashes()
    if path.exists():
        previous = json.loads(path.read_text())
        if previous["hashes"] != hashes:
            raise RuntimeError("Source version changed; use a new output directory.")
        if previous.get("finished"):
            return
    record = dict(
        family=family,
        index=index,
        hashes=hashes,
        finished=False,
        success=False,
        converged=False,
        stage="smoke" if smoke else "SBC",
        ranks={},
        error=None,
    )
    write(path, record)
    start = time.monotonic()
    try:
        shape = family.split("_")[0]
        structure = "response_specific" if family.endswith("separate") else "shared"
        tree, _, obs, spec, truth = generate(
            shape, index, prior=True, structure=structure
        )
        fit = tree.pcm.pgls_nonlinear_hierarchical(
            ["a", "b"],
            "x",
            obs,
            assay_spec=spec,
            shape=shape,
            cutoffs=structure,
            cutoff_bounds=cfg["cutoff_bounds"],
            num_chains=2 if smoke else cfg["chains"],
            num_samples=20 if smoke else cfg["samples"],
            warmup_steps=10 if smoke else cfg["warmup"],
            seed=MANIFEST["seed"] + 70000 + index,
            checkpoint_path=path.with_suffix(".pkl"),
            resume=True,
        )
        # Declared extensions; unsuccessful runs and their diagnostics are retained.
        extension = []
        if not smoke:
            for count in cfg["extension_samples"]:
                if fit.converged or not fit.complete:
                    break
                fit = fit.continue_sampling(
                    count, checkpoint_path=path.with_suffix(".pkl")
                )
                extension.append(count)
        record.update(
            success=fit.complete, converged=fit.converged, extensions=extension
        )
        fit.diagnostics.to_csv(path.with_suffix(".diagnostics.csv"), index=False)
        if fit.converged:
            ess = fit.diagnostics.ess_bulk.dropna().min()
            available = fit.draws["population"].shape[1]
            stride = max(
                1, int(np.ceil(fit.draws["population"].shape[0] * available / ess))
            )
            rng = np.random.default_rng(MANIFEST["seed"] + 80000 + index)
            for key, value in truth.items():
                if key not in fit.draws:
                    continue
                sample = fit.draws[key][:, ::stride].reshape(-1, *value.shape)
                if len(sample) < cfg["rank_draws"]:
                    continue
                sample = sample[
                    rng.choice(len(sample), cfg["rank_draws"], replace=False)
                ]
                ranks = np.sum(sample < value, axis=0)
                for ix in np.ndindex(value.shape):
                    record["ranks"][key + str(ix)] = int(ranks[ix])
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record.update(finished=True, seconds=time.monotonic() - start)
    write(path, record)


def report(output):
    records = [
        json.loads(p.read_text())
        for p in output.glob("*.json")
        if p.name != "report.json"
    ]
    result = {
        "attempted": len(records),
        "finished": sum(r["finished"] for r in records),
        "success": sum(r["success"] for r in records),
        "frequentist": {},
        "SBC": {},
        "calibration_claim": False,
    }
    for scenario in MANIFEST["frequentist"]["scenarios"]:
        selected = [r for r in records if r.get("scenario") == scenario]
        valid = [r for r in selected if r["success"] and r["pvalue"] is not None]
        if not selected:
            continue
        rejections = sum(r["pvalue"] <= 0.05 for r in valid)
        interval = (
            binomtest(rejections, len(valid)).proportion_ci(confidence_level=0.95)
            if valid
            else None
        )
        lo, hi = MANIFEST["frequentist"]["acceptable_rejection_range"]
        versions = {json.dumps(r["hashes"], sort_keys=True) for r in selected}
        current_version = all(r["hashes"] == source_hashes() for r in selected)
        gate = bool(
            len(valid) >= 1000
            and len(valid) == len(selected)
            and all(
                r["stage"] == "confirmation" and r["bootstrap"] >= 999 for r in valid
            )
            and interval.low >= lo
            and interval.high <= hi
            and len(versions) == 1
            and current_version
        )
        result["frequentist"][scenario] = dict(
            attempted=len(selected),
            valid=len(valid),
            rejections=rejections,
            binomial_interval=[interval.low, interval.high] if interval else None,
            gate=gate,
            source_versions=len(versions),
            matches_current_sources=current_version,
        )
    for family in MANIFEST["bayesian"]["families"]:
        selected = [r for r in records if r.get("family") == family]
        if not selected:
            continue
        valid = [r for r in selected if r["converged"] and r["ranks"]]
        keys = set.intersection(*(set(r["ranks"]) for r in valid)) if valid else set()
        # Simultaneous DKW envelopes across coordinates; no independence across
        # coordinates is assumed (union bound). Independent datasets required.
        bound = (
            np.sqrt(np.log(2 * max(1, len(keys)) / 0.05) / (2 * len(valid)))
            if valid
            else None
        )
        bad = []
        m = MANIFEST["bayesian"]["rank_draws"]
        for key in keys:
            values = np.array([r["ranks"][key] for r in valid])
            discrepancy = max(
                abs(np.mean(values <= j) - (j + 1) / (m + 1)) for j in range(m + 1)
            )
            if discrepancy > bound:
                bad.append(key)
        gate = bool(
            len(valid) >= 200
            and len(valid) == len(selected)
            and not bad
            and keys
            and all(r["stage"] == "SBC" for r in valid)
            and all(r["hashes"] == source_hashes() for r in selected)
        )
        result["SBC"][family] = dict(
            attempted=len(selected),
            eligible=len(valid),
            simultaneous_bound=bound,
            flagged=bad,
            gate=gate,
            source_versions=len(
                {json.dumps(r["hashes"], sort_keys=True) for r in selected}
            ),
            matches_current_sources=all(
                r["hashes"] == source_hashes() for r in selected
            ),
            note="Any incomplete/nonconverged dataset withholds the gate; eligible-subset ranks alone are insufficient.",
        )
    write(output / "report.json", result)
    print(json.dumps(result, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["fixed", "sbc", "report"])
    parser.add_argument("--scenario", default="linear_vs_shared_step")
    parser.add_argument("--family", default="step_shared")
    parser.add_argument(
        "--stage", choices=["smoke", "pilot", "confirmation"], default="smoke"
    )
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int)
    parser.add_argument("--output", type=Path, default=ROOT / "results-smoke")
    args = parser.parse_args()
    if args.mode == "report":
        report(args.output)
        return
    if args.mode == "fixed":
        spec = MANIFEST["frequentist"].get(args.stage, dict(datasets=2, bootstrap=9))
        for i in range(args.start, args.start + (args.count or spec["datasets"])):
            fixed_trial(args.scenario, i, args.stage, spec["bootstrap"], args.output)
    else:
        for i in range(
            args.start,
            args.start + (args.count or (2 if args.stage == "smoke" else 200)),
        ):
            sbc_trial(args.family, i, args.output, args.stage == "smoke")
    report(args.output)


if __name__ == "__main__":
    main()
