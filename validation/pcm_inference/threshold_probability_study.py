"""Repeated independent fits compare category estimators against scalar quadrature.

This small fixed-cut star has an independently integrable root posterior. Repeat
seeds assess actual estimation error as well as reported MCSE. It is an estimator
check, not a simulation-based calibration experiment or a large-tree benchmark.
"""

import argparse
import hashlib
import json
import multiprocessing
import time
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import (
    _fit,
    _probability_summary,
)
from validation.pcm_inference.compare_threshold_samplers import clean, source_provenance
from validation.pcm_inference.threshold_references import star_root_moments

HERE = Path(__file__).resolve().parent
SPEC = dict(
    replicates=24,
    nchains=4,
    nsteps=1500,
    burnin=300,
    thin=1,
    tree="(a:.2,b:.7,c:1.4);",
    observed=[0, 1, 2],
    cuts=[0.0, 0.8],
    root_mean=-0.2,
    root_sd=2.0,
    seed_family=61326,
)


def task(args):
    """Save independent draws and both estimates; never choose seeds by outcome."""
    index, cache = args
    path = Path(cache) / f"{index:02d}.json"
    if path.exists():
        row = json.loads(path.read_text())
        if (
            row["spec"] != SPEC
            or row["draw_sha256"]
            != hashlib.sha256(path.with_suffix(".npz").read_bytes()).hexdigest()
        ):
            raise ValueError("Changed configuration or corrupted archive.")
        return row
    tree = toytree.tree(SPEC["tree"])
    model = ThresholdTreeModel(
        tree,
        pd.Series(SPEC["observed"]),
        3,
        thresholds=SPEC["cuts"],
        priors={k: SPEC[k] for k in ("root_mean", "root_sd")},
    )
    start = time.process_time()
    fit = _fit(
        model,
        seed=np.random.SeedSequence([SPEC["seed_family"], index]),
        **{k: SPEC[k] for k in ("nchains", "nsteps", "burnin", "thin")},
    )
    elapsed = time.process_time() - start
    row = dict(
        replicate=index,
        spec=SPEC,
        complete=fit.complete,
        converged=fit.converged,
        cpu_seconds=elapsed,
        provenance=source_provenance(),
        estimators={},
    )
    if fit.complete:
        for method in ("conditional", "indicator"):
            p, e, records = _probability_summary(model, fit, method)
            row["estimators"][method] = dict(
                probabilities=p[model.root],
                mcse=e[model.root],
                status=[records[(model.root, s)]["status"] for s in range(3)],
            )
    np.savez_compressed(
        path.with_suffix(".npz"),
        liabilities=fit.group_liability_draws,
        thresholds=fit.threshold_draws,
    )
    row["draw_sha256"] = hashlib.sha256(
        path.with_suffix(".npz").read_bytes()
    ).hexdigest()
    path.write_text(json.dumps(clean(row), sort_keys=True, allow_nan=False))
    return clean(row)


def score(rows):
    """Use independently integrated truth, retaining every replicate and failure."""
    prior = {k: SPEC[k] for k in ("root_mean", "root_sd")}
    reference = star_root_moments(
        [0.2, 0.7, 1.4], SPEC["observed"], SPEC["cuts"], **prior
    )
    bounds = [-np.inf, *SPEC["cuts"], np.inf]
    target = np.array(
        [
            star_root_moments(
                [0.2, 0.7, 1.4],
                SPEC["observed"],
                SPEC["cuts"],
                root_interval=(a, b),
                **prior,
            )["probability"]
            / reference["probability"]
            for a, b in zip(bounds[:-1], bounds[1:])
        ]
    )
    summary = {}
    for method in ("conditional", "indicator"):
        completed = [r for r in rows if r["complete"]]
        p = np.array([r["estimators"][method]["probabilities"] for r in completed])
        mcse = np.array(
            [r["estimators"][method]["mcse"] for r in completed], dtype=float
        )
        error = p - target
        summary[method] = dict(
            bias=error.mean(axis=0),
            rmse=np.sqrt((error**2).mean(axis=0)),
            empirical_sd=p.std(axis=0, ddof=1),
            rms_reported_mcse=np.sqrt((mcse**2).mean(axis=0)),
            max_abs_standardized_error=np.nanmax(np.abs(error) / mcse),
            undefined_mcse=int((~np.isfinite(mcse)).sum()),
        )
    return dict(
        spec=SPEC,
        target=target,
        reference=reference,
        summary=summary,
        complete=sum(r["complete"] for r in rows),
        converged=sum(r["converged"] for r in rows),
        replicates=[
            {k: v for k, v in r.items() if k not in ("spec", "provenance")}
            for r in rows
        ],
        source_sha256=sorted(set(r["provenance"]["source_sha256"] for r in rows)),
    )


def main():
    """Run all prespecified seeds or score only already saved task records."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["fit", "score", "all"], default="all")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-probability"
    )
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    if args.stage != "score":
        with multiprocessing.get_context("spawn").Pool(args.jobs) as pool:
            rows = pool.map(
                task, [(i, str(args.cache)) for i in range(SPEC["replicates"])]
            )
    else:
        rows = [
            json.loads((args.cache / f"{i:02d}.json").read_text())
            for i in range(SPEC["replicates"])
        ]
    if args.stage != "fit":
        result = score(rows)
        (HERE / "results-threshold-probability-estimators.json").write_text(
            json.dumps(clean(result), indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        print(json.dumps(clean(result["summary"]), indent=2))


if __name__ == "__main__":
    main()
