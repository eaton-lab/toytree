"""Independent hierarchical Gaussian references and recorded SBC/recovery pilots."""

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.linalg import cho_solve
from scipy.stats import beta as beta_dist
from scipy.stats import multivariate_normal, norm

import toytree

ROOT = Path(__file__).resolve().parent
MANIFEST = json.loads((ROOT / "manifest.json").read_text())


def geometry(n, rng):
    """Branch-incidence construction independent of production PGLS kernels."""
    tree = toytree.rtree.unittree(n, seed=int(rng.integers(2**31)))
    incidence = np.zeros((n, tree.nnodes - 1))
    for i in range(n):
        node = tree[i]
        while node.up is not None:
            incidence[i, node.idx] = np.sqrt(node.dist)
            node = node.up
    K = incidence @ incidence.T
    return tree, K / K.diagonal().max()


def generate(index, scenario):
    """Forward latent states and specimens, using only NumPy random draws."""
    rng = np.random.default_rng(
        np.random.SeedSequence(
            [
                MANIFEST["seed"],
                index,
                {"known": 0, "replicate": 1, "fixed": 2, "quadrature": 3}[scenario],
            ]
        )
    )
    cfg = MANIFEST[
        {
            "known": "sbc_known_covariance",
            "replicate": "sbc_replicate_pilot",
            "fixed": "fixed_truth_pilot",
            "quadrature": "quadrature",
        }[scenario]
    ]
    tree, K = geometry(cfg["tips"], rng)
    n = len(K)
    beta = rng.normal(0, 1.5, 2) if scenario != "fixed" else np.array([0.2, 0.8])
    if scenario in ["known", "quadrature"]:
        mu, sx, sy, lam, wx, wy, pooling = 0, 0.8, 0.5, 0.6, 0.3, 0.4, 0
    elif scenario == "replicate":
        mu = rng.normal(0, 1.5)
        sx, sy = np.abs(rng.normal(size=2))
        wx, wy = np.abs(rng.normal(0, 0.5, 2))
        lam = rng.uniform()
        pooling = 0
    else:
        mu, sx, sy, lam, wx, wy, pooling = 0, 1, 0.5, 0.7, 0.6, 0.4, 0.35
    Ky = lam * K + (1 - lam) * np.diag(K.diagonal())
    latent_x = mu + sx * np.linalg.cholesky(K) @ rng.normal(size=n)
    latent_y = (
        beta[0] + beta[1] * latent_x + sy * np.linalg.cholesky(Ky) @ rng.normal(size=n)
    )
    obs, spec, errors = {}, {}, {}
    r = cfg.get("replicates", 1)
    for assay, trait, state, sd in [
        ("RNA", "x", latent_x, wx),
        ("LCMS", "y", latent_y, wy),
    ]:
        sd_i = sd * np.exp(pooling * rng.normal(size=n))
        vals = state[:, None] + sd_i[:, None] * rng.normal(size=(n, r))
        frame = pd.DataFrame(
            [
                {"species": tip, "sample": f"{assay}_{i}_{j}", trait: vals[i, j]}
                for i, tip in enumerate(tree.get_tip_labels())
                for j in range(r)
            ]
        )
        obs[assay] = frame
        spec[assay] = {"traits": [trait], "pooling": pooling}
        errors[assay] = {
            row["sample"]: pd.DataFrame([[sd**2]], index=[trait], columns=[trait])
            for _, row in frame.iterrows()
        }
    kwargs = dict(assay_spec=spec)
    if scenario in ["known", "quadrature"]:
        kwargs.update(
            lambda_=lam,
            error_cov=errors,
            fixed={
                "predictor_mean": [mu],
                "predictor_cov": [[sx * sx]],
                "residual_cov": [[sy * sy]],
            },
        )
    truth = dict(
        beta=beta.tolist(), mu=mu, sx=sx, sy=sy, lam=lam, wx=wx, wy=wy, pooling=pooling
    )
    return tree, K, obs, kwargs, truth, cfg


def one(index, scenario):
    """Retain every fit, numerical failure and sampling diagnostic."""
    import torch

    torch.set_num_threads(1)
    started = time.time()
    tree, K, obs, kwargs, truth, cfg = generate(index, scenario)
    record = dict(index=index, scenario=scenario, truth=truth, complete=False)
    try:
        fit = tree.pcm.pgls_hierarchical(
            ["y"],
            ["x"],
            obs,
            **kwargs,
            num_chains=cfg["chains"],
            num_samples=cfg["draws"],
            warmup_steps=cfg["warmup"],
            seed=20261100 + index,
            target_accept_prob=cfg.get("target_accept", 0.9),
        )
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            chains=fit.sampler.chains.to_dict(orient="records"),
            settings=fit.sampler.settings,
            fingerprint=fit.model_spec["fingerprint"],
        )
        if fit.complete:
            trace = fit.draws["beta"][:, :, :, 0]
            diag = fit.diagnostics.query("block == 'beta'")
            means = trace.mean((0, 1))
            quantiles = np.quantile(trace.reshape(-1, 2), [0.025, 0.975], axis=0)
            record.update(
                mean=means.tolist(),
                interval=quantiles.tolist(),
                coverage=(
                    (quantiles[0] <= truth["beta"]) & (quantiles[1] >= truth["beta"])
                ).tolist(),
                diagnostics=fit.diagnostics.to_dict(orient="records"),
            )
            ess = float(diag.ess_bulk.min())
            spacing = (
                max(10, int(np.ceil(trace.shape[0] * trace.shape[1] / ess)))
                if np.isfinite(ess) and ess > 0
                else 100000
            )
            thinned = trace[:, ::spacing].reshape(-1, 2)
            record["rank_spacing"] = spacing
            if len(thinned) >= 20 and scenario in {"known", "replicate"}:
                select = np.linspace(0, len(thinned) - 1, 20, dtype=int)
                # Jitter makes ranks continuous under calibrated exchangeability.
                ranks = (
                    np.sum(thinned[select] < np.array(truth["beta"]), axis=0)
                    + np.random.default_rng(9090 + index).random(2)
                ) / 21
                record["ranks"] = ranks.tolist()
            if scenario == "quadrature":
                ref = quadrature(K, obs, truth)
                record["reference"] = ref
                record["mean_error"] = (means - np.array(ref["mean"])).tolist()
                record["mcse"] = diag.mcse_mean.tolist()
        record["seconds"] = time.time() - started
    except Exception as exc:
        record.update(error=repr(exc), seconds=time.time() - started)
    return record


def quadrature(K, obs, truth):
    """Integrate intercept analytically and slope by independent scalar quadrature."""
    tips = sorted(obs["RNA"].species.unique(), key=lambda x: int(x[1:]))
    x = obs["RNA"].set_index("species").loc[tips, "x"].to_numpy()
    y = obs["LCMS"].set_index("species").loc[tips, "y"].to_numpy()
    Cx = 0.64 * K
    L = np.linalg.cholesky(Cx + 0.09 * np.eye(len(K)))
    mx = Cx @ cho_solve((L, True), x)
    Vx = Cx - Cx @ cho_solve((L, True), Cx)
    R = 0.25 * (0.6 * K + 0.4 * np.diag(K.diagonal())) + 0.16 * np.eye(len(K))
    ones = np.ones(len(K))

    def terms(b):
        cov = R + b * b * Vx
        chol = np.linalg.cholesky(cov)
        variance = 1 / (1 / 2.25 + ones @ cho_solve((chol, True), ones))
        mean = variance * ones @ cho_solve((chol, True), y - b * mx)
        logweight = norm.logpdf(b, scale=1.5) + multivariate_normal.logpdf(
            y, b * mx, cov + 2.25 * np.outer(ones, ones)
        )
        return logweight, mean, variance

    peak = max(terms(b)[0] for b in np.linspace(-8, 8, 401))

    def integrate(fn):
        return quad(
            lambda b: np.exp(terms(b)[0] - peak) * fn(b, *terms(b)[1:]),
            -np.inf,
            np.inf,
            epsabs=1e-10,
        )[0]

    mass = integrate(lambda b, m, v: 1)
    mean = np.array([integrate(lambda b, m, v: m), integrate(lambda b, m, v: b)]) / mass
    second = (
        np.array(
            [
                [
                    integrate(lambda b, m, v: v + m * m),
                    integrate(lambda b, m, v: m * b),
                ],
                [integrate(lambda b, m, v: m * b), integrate(lambda b, m, v: b * b)],
            ]
        )
        / mass
    )
    return dict(
        mean=mean.tolist(),
        covariance=(second - np.outer(mean, mean)).tolist(),
        normalizer=mass,
    )


def main():
    """Run a recorded study with a frozen seed sequence; never drop failures."""
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "scenario", choices=["known", "replicate", "fixed", "quadrature"]
    )
    parser.add_argument("--replicates", type=int)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    count = args.replicates or (
        200 if args.scenario == "known" else 1 if args.scenario == "quadrature" else 24
    )
    destination = ROOT / f"results-{args.scenario}.json"
    previous = json.loads(destination.read_text()) if destination.exists() else {}
    if previous and previous["manifest"] != MANIFEST:
        raise ValueError("Existing checkpoint uses a different manifest.")
    records = previous.get("records", [])
    done = {r["index"] for r in records}
    if len(done) != len(records) or any(i < 0 or i >= count for i in done):
        raise ValueError("Checkpoint indices conflict with requested dataset count.")

    def checkpoint():
        result = dict(
            manifest=MANIFEST,
            requested_datasets=count,
            records=sorted(records, key=lambda r: r["index"]),
            environment=dict(python=os.sys.version),
        )
        temp = destination.with_suffix(".json.tmp")
        temp.write_text(
            json.dumps(
                result,
                indent=2,
                default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x),
            )
        )
        temp.replace(destination)

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(one, index, args.scenario): index
            for index in range(count)
            if index not in done
        }
        for future in as_completed(futures):
            try:
                record = future.result()
            except Exception as exc:
                record = dict(
                    index=futures[future],
                    scenario=args.scenario,
                    complete=False,
                    error=repr(exc),
                )
            records.append(record)
            checkpoint()
            print(f"{args.scenario}: {len(records)}/{count} saved", flush=True)
    valid = [
        r for r in records if "ranks" in r and args.scenario in {"known", "replicate"}
    ]
    summary = dict(
        datasets=count,
        complete=sum(r["complete"] for r in records),
        converged=sum(r.get("converged", False) for r in records),
        rank_datasets=len(valid),
    )
    if valid:
        ranks = np.array([r["ranks"] for r in valid])
        N = len(ranks)
        ordered = np.sort(ranks, axis=0)
        distance = np.maximum(
            np.max(np.arange(1, N + 1)[:, None] / N - ordered, axis=0),
            np.max(ordered - np.arange(N)[:, None] / N, axis=0),
        )
        envelope = np.sqrt(np.log(2 * 2 / 0.05) / (2 * N))
        summary.update(
            rank_ecdf_distance=distance.tolist(),
            simultaneous_dkw_bound=float(envelope),
            rank_gate=bool(len(valid) == count and (distance <= envelope).all()),
        )
    complete = [r for r in records if "coverage" in r]
    if complete:
        cov = np.sum([r["coverage"] for r in complete], axis=0)
        N = len(complete)
        summary.update(
            coverage=(cov / N).tolist(),
            coverage_intervals=[
                [
                    float(beta_dist.ppf(0.025, k, N - k + 1)) if k else 0,
                    float(beta_dist.ppf(0.975, k + 1, N - k)) if k < N else 1,
                ]
                for k in cov
            ],
        )
    result = dict(
        manifest=MANIFEST,
        summary=summary,
        records=records,
        environment=dict(python=os.sys.version),
    )
    (ROOT / f"results-{args.scenario}.json").write_text(
        json.dumps(
            result,
            indent=2,
            default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x),
        )
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
