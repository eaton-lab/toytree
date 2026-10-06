"""Calibrate OU posterior probability means against independent integrals.

Each case has eight independent four-chain fits. Both estimators use the same
fit; every outcome, including failed diagnostics, remains in the score. Analytic
references, fit tasks, and scoring are separate stages. This validates mean MCSE,
not the quantiles of an estimator sequence or universal convergence guarantees.
"""

import argparse
import ast
import hashlib
import json
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_ou_alpha_study import source_record
from validation.pcm_inference.threshold_ou_reference import (
    REFERENCE_CASES,
    missing_tip_target,
)
from validation.pcm_inference.threshold_ou_study import ROOT, write_json

VERSION = "threshold-probability-mean-v1"
CASES = ("alpha", "joint", "regime", "alpha_prior_root")
REPETITIONS = 8


def fit_settings(name):
    """Match root, priors and cuts to the independently specified reference case."""
    config = REFERENCE_CASES[name]
    times = config["times"] + [0.45]
    tree = toytree.tree("(" + ",".join(f"t{i}:{t}" for i, t in enumerate(times)) + ");")
    data = pd.Series(config["states"], index=range(len(config["times"])))
    free = config["free"]
    settings = dict(
        model="OU",
        alpha=config["alpha"],
        optimum=config["optima"][0],
        thresholds=config["cuts"],
        sampler="blocked",
    )
    priors = {}
    if "log_alpha" in free:
        settings["alpha"] = None
        priors.update(zip(["log_alpha_mean", "log_alpha_sd"], free["log_alpha"]))
    if "root" in free:
        settings["root_model"] = "prior"
        priors.update(zip(["root_mean", "root_sd"], free["root"]))
    if "codes" in config:
        settings["regime"] = pd.Series(config["codes"] + [len(config["optima"]) - 1, 0])
        settings["optimum"] = {i: None for i in range(len(config["optima"]))}
        for key, offset in [("optimum_mean", 0), ("optimum_sd", 1)]:
            priors[key] = {
                i: free[f"optimum[{i}]"][offset] for i in range(len(config["optima"]))
            }
    elif "optimum[0]" in free:
        settings["optimum"] = None
        priors.update(zip(["optimum_mean", "optimum_sd"], free["optimum[0]"]))
    return tree, data, dict(settings, priors=priors)


def source():
    """Record every fit/configuration dependency, excluding documentation changes."""
    record = source_record()
    for path in [Path(__file__), Path(__file__).with_name("threshold_ou_reference.py")]:
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        record["files"][str(path.relative_to(ROOT))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    record["sha256"] = hashlib.sha256(
        json.dumps(
            {"files": record["files"], "environment": record["environment"]},
            sort_keys=True,
        ).encode()
    ).hexdigest()
    return record


def tasks_for(cache, provenance):
    """Use independent fitting streams with a fixed, unreplaced seed family."""
    seeds = np.random.SeedSequence(493215).spawn(len(CASES) * REPETITIONS)
    return [
        dict(
            case=name,
            repetition=i,
            seed=int(seeds[j * REPETITIONS + i].generate_state(1)[0]),
            source=provenance["sha256"],
            path=str(cache / f"{name}-{i:02d}.json"),
            version=VERSION,
            nsteps=6000,
            burnin=1500,
            nchains=4,
        )
        for j, name in enumerate(CASES)
        for i in range(REPETITIONS)
    ]


def fit_task(task):
    """Save model-based posterior probabilities and diagnostics from one chain set."""
    path = Path(task["path"])
    if path.exists():
        if json.loads(path.read_text())["task"] != task:
            raise ValueError(f"Changed cached task: {path}")
        return path.name, "cached"
    record = dict(task=task, complete=False, converged=False, records=[])
    try:
        tree, data, settings = fit_settings(task["case"])
        fit = tree.pcm.fit_discrete_threshold_mcmc(
            data,
            3,
            **settings,
            nchains=task["nchains"],
            nsteps=task["nsteps"],
            burnin=task["burnin"],
            seed=task["seed"],
        )
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
        )
        if not fit.complete:
            raise RuntimeError("Incomplete chain set")
        for method in ("conditional", "indicator"):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                asr = tree.pcm.infer_ancestral_states_discrete_threshold(
                    data, 3, model_fit=fit, probability_method=method
                )
            for state, row in (
                asr["probability_diagnostics"].loc[tree.ntips - 1].iterrows()
            ):
                record["records"].append(
                    dict(method=method, state=state, **row.to_dict())
                )
        np.savez_compressed(
            path.with_suffix(".npz"),
            liabilities=fit.group_liability_draws,
            thresholds=fit.threshold_draws,
            process=fit.process_draws,
        )
        record["draw_sha256"] = hashlib.sha256(
            path.with_suffix(".npz").read_bytes()
        ).hexdigest()
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    write_json(path, record)
    return path.name, record.get("error", f"complete={record['complete']}")


def reference_task(name):
    """Double-check quadrature tolerances separately from any fitted estimates."""
    coarse = missing_tip_target(name, tolerance=2e-8)
    fine = missing_tip_target(name, tolerance=2e-10)
    error = max(abs(np.array(coarse["probabilities"]) - fine["probabilities"]))
    if error > 2e-7:
        raise ValueError("Reference refinement failed")
    return name, dict(coarse=coarse, fine=fine, refinement_difference=error)


def score(manifest, references, cache, output):
    """Assess actual estimation error, mean MCSE and the probability status rule."""
    rows, missing, failures = [], [], []
    for task in manifest["tasks"]:
        path = cache / Path(task["path"]).name
        if not path.exists():
            missing.append(path.name)
            continue
        record = json.loads(path.read_text())
        if record["task"] != task:
            raise ValueError(f"Changed cached task: {path}")
        if record.get("error") or not record["complete"] or len(record["records"]) != 6:
            failures.append(
                dict(task=task, error=record.get("error", "incomplete records"))
            )
            continue
        if (
            hashlib.sha256(path.with_suffix(".npz").read_bytes()).hexdigest()
            != record["draw_sha256"]
        ):
            raise ValueError("Draw archive checksum mismatch")
        target = references[task["case"]]["fine"]["probabilities"]
        for row in record["records"]:
            error = row["mean"] - target[row["state"]]
            mcse = row["mcse_mean"]
            rows.append(
                dict(
                    case=task["case"],
                    repetition=task["repetition"],
                    **row,
                    error=error,
                    within_six_mcse=mcse is not None and abs(error) <= 6 * mcse + 2e-7,
                )
            )
    frame = pd.DataFrame(rows)
    summaries = []
    if len(frame):
        for key, part in frame.groupby(["case", "method", "state"]):
            summaries.append(
                dict(
                    case=key[0],
                    method=key[1],
                    state=key[2],
                    n=len(part),
                    mean_error=part.error.mean(),
                    empirical_sd=part["mean"].std(ddof=1),
                    rms_mcse=np.sqrt(np.mean(part.mcse_mean**2)),
                    covered_two_mcse=int(
                        (abs(part.error) <= 2 * part.mcse_mean + 2e-7).sum()
                    ),
                    probability_checks_passed=int(part.status.eq("passed").sum()),
                )
            )
    passed = bool(
        not missing
        and not failures
        and len(rows) == len(manifest["tasks"]) * 6
        and all(r["within_six_mcse"] for r in rows)
    )
    report = dict(
        version=VERSION,
        source=manifest["source"],
        passed=passed,
        missing=missing,
        failures=failures,
        references=references,
        summaries=summaries,
        comparisons=rows,
    )
    write_json(output, report)
    print(f"passed={passed}; {len(rows)} comparisons", flush=True)


def main():
    """Execute one stage without implicitly refitting or overwriting other stages."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["fit", "reference", "score"], required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    cache = args.cache.resolve()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.stage == "reference":
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            references = dict(pool.map(reference_task, CASES))
        write_json(cache / "references.json", references)
    elif args.stage == "score":
        if args.output is None:
            parser.error("--output is required for score")
        score(
            json.loads((cache / "manifest.json").read_text()),
            json.loads((cache / "references.json").read_text()),
            cache,
            args.output,
        )
    else:
        provenance = source()
        manifest = dict(
            version=VERSION, source=provenance, tasks=tasks_for(cache, provenance)
        )
        path = cache / "manifest.json"
        if path.exists() and json.loads(path.read_text()) != manifest:
            raise ValueError("Manifest differs; use a fresh cache")
        write_json(path, manifest)
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for future in as_completed(
                [pool.submit(fit_task, t) for t in manifest["tasks"]]
            ):
                print(*future.result(), flush=True)


if __name__ == "__main__":
    main()
