"""Repeat OU ancestral estimators against independent integrated probability targets."""

import argparse
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.pcm_inference.threshold_ou_reference import (
    REFERENCE_CASES,
    missing_tip_target,
)
from validation.pcm_inference.threshold_ou_study import provenance, write_json


def repeat(task):
    """Fit one independent chain set with an entirely missing extra terminal."""
    name, repetition, seed, cache = task
    path = Path(cache) / f"{name}-{repetition}.json"
    if path.exists():
        import json

        return json.loads(path.read_text())
    config = REFERENCE_CASES[name]
    times = config["times"] + [0.45]
    tree = toytree.tree("(" + ",".join(f"t{i}:{t}" for i, t in enumerate(times)) + ");")
    data = pd.Series(config["states"], index=range(len(config["times"])))
    settings = dict(
        model="OU",
        alpha=config["alpha"],
        optimum=config["optima"][0],
        thresholds=config["cuts"],
    )
    free, priors = config["free"], {}
    if "log_alpha" in free:
        settings["alpha"] = None
        priors.update(zip(["log_alpha_mean", "log_alpha_sd"], free["log_alpha"]))
    if "codes" in config:
        settings["regime"] = pd.Series(config["codes"] + [1, 0])
        settings["optimum"] = {i: None for i in range(len(config["optima"]))}
        priors["optimum_mean"] = {
            i: free[f"optimum[{i}]"][0] for i in range(len(config["optima"]))
        }
        priors["optimum_sd"] = {
            i: free[f"optimum[{i}]"][1] for i in range(len(config["optima"]))
        }
    elif "optimum[0]" in free:
        settings["optimum"] = None
        priors.update(zip(["optimum_mean", "optimum_sd"], free["optimum[0]"]))
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        3,
        **settings,
        priors=priors,
        nchains=4,
        nsteps=6000,
        burnin=1500,
        seed=seed,
    )
    records = []
    for method in ["conditional", "indicator"]:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            asr = tree.pcm.infer_ancestral_states_discrete_threshold(
                data, 3, model_fit=fit, probability_method=method
            )
        frame = asr["probability_diagnostics"].loc[tree.ntips - 1]
        for state, row in frame.iterrows():
            records.append(
                dict(
                    method=method,
                    state=state,
                    mean=row["mean"],
                    mcse=row.mcse_mean,
                    rhat=row.rhat,
                    ess_mean=row.ess_mean,
                    fixed=row.fixed,
                )
            )
    result = dict(
        case=name,
        repetition=repetition,
        seed=seed,
        complete=fit.complete,
        converged=fit.converged,
        records=records,
    )
    write_json(path, result)
    return result


def main():
    """Report repeated-run errors and retain every run, including poor mixing."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    names = ["alpha", "joint", "regime"]
    references = {}
    for name in names:
        coarse = missing_tip_target(name, tolerance=2e-8)
        fine = missing_tip_target(name, tolerance=2e-10)
        references[name] = dict(coarse=coarse, fine=fine)
        assert (
            max(abs(np.array(coarse["probabilities"]) - fine["probabilities"])) < 2e-7
        )
    tasks = []
    streams = np.random.SeedSequence(347159).spawn(24)
    for i, name in enumerate(names):
        for repetition in range(8):
            tasks.append(
                (
                    name,
                    repetition,
                    int(streams[i * 8 + repetition].generate_state(1)[0]),
                    str(args.cache),
                )
            )
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(repeat, tasks))
    rows = []
    for result in results:
        target = references[result["case"]]["fine"]["probabilities"]
        for row in result["records"]:
            error = row["mean"] - target[row["state"]]
            rows.append(
                dict(
                    case=result["case"],
                    repetition=result["repetition"],
                    **row,
                    error=error,
                    passed=abs(error) <= 6 * row["mcse"] + 2e-7,
                )
            )
    frame = pd.DataFrame(rows)
    summaries = []
    for key, part in frame.groupby(["case", "method", "state"]):
        summaries.append(
            dict(
                case=key[0],
                method=key[1],
                state=key[2],
                n=len(part),
                mean_error=part.error.mean(),
                empirical_sd=part["mean"].std(ddof=1),
                rms_mcse=np.sqrt(np.mean(part.mcse**2)),
                covered_two_mcse=int((abs(part.error) <= 2 * part.mcse + 2e-7).sum()),
            )
        )
    report = dict(
        passed=bool(frame.passed.all()),
        comparisons=len(frame),
        source=provenance(),
        references=references,
        repetitions=results,
        summaries=summaries,
        comparisons_detail=rows,
    )
    write_json(args.output, report)
    print(f"passed={report['passed']}; {len(frame)} comparisons", flush=True)
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
