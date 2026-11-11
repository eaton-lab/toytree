"""Capture unit-bound benchmark stops and rescore observation bounds offline.

The diagnostic replay uses the first two original balanced-tree chain streams
and unchanged iteration/per-integral/per-chain controls. Only the new observation
bound is disabled in its isolated worker. This is a diagnostic experiment, not
a replacement for the four-chain benchmark. Score-only execution never refits.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from toytree.pcm.src.threshold._threshold_model import cuts_from_log_gaps
from validation.pcm_inference.compare_threshold_samplers import clean, digest
from validation.pcm_inference.research.threshold import (
    _threshold_pruning_sampler as sampler,
)
from validation.pcm_inference.research.threshold._threshold_pruning_bounds import (
    ObservationBound,
    observation_log_bound,
)
from validation.pcm_inference.run_validation import StripDocstrings, write_json
from validation.pcm_inference.threshold_pruning_posterior_study import (
    HERE,
    cases,
    evaluate_task,
    make_model,
    provenance,
)


def unit_bound_task(task):
    """Run an isolated diagnostic fit with only the original bound of one."""
    original = sampler.observation_log_bound
    sampler.observation_log_bound = lambda *args: (0.0, None)
    try:
        return evaluate_task(task)
    finally:
        sampler.observation_log_bound = original


def audit_source():
    """Include the diagnostic policy alongside the numerical source provenance."""
    result = provenance()
    syntax = ast.dump(StripDocstrings().visit(ast.parse(Path(__file__).read_text())))
    result["audit_source_sha256"] = hashlib.sha256(syntax.encode()).hexdigest()
    return result


def score(manifest, output):
    """Reconstruct proposed-point bounds from saved stops without integration."""
    saved = json.loads(Path(manifest).read_text())
    source = audit_source()
    for key in ("source_sha256", "audit_source_sha256"):
        if source[key] != saved["provenance"][key]:
            raise ValueError("Audit scoring requires the recorded numerical source.")
    rows, fit_rows = [], []
    for task in saved["tasks"]:
        path = Path(task["path"])
        if not path.exists():
            fit_rows.append(dict(id=task["id"], complete=False, error="missing task"))
            continue
        record = json.loads(path.read_text())
        if record["identity"] != task["identity"]:
            raise ValueError("Diagnostic cache identity mismatch.")
        model, _ = make_model(task["case"])
        geometry = ObservationBound.from_model(model)
        diagnostics = record.get("chain_diagnostics") or []
        fit_rows.append(
            dict(
                id=task["id"],
                complete=record["complete"],
                seconds=record["seconds"],
                error=record["error"],
                chain_diagnostics=diagnostics,
            )
        )
        for chain in diagnostics:
            failure = chain.get("failure")
            if not failure:
                continue
            row = dict(
                chain=chain["chain"],
                case=task["case"]["id"],
                failure=failure,
                screenable=False,
                observation_would_reject=None,
            )
            if failure["stage"] == "proposal" and failure.get("uniform") is not None:
                logs = np.array(failure["proposed_log_gaps"])
                cuts = cuts_from_log_gaps(logs)
                log_bound, group = observation_log_bound(cuts, geometry)
                prior = sampler._log_prior(model, logs)
                log_uniform = (
                    np.log(failure["uniform"]) if failure["uniform"] else -np.inf
                )
                unit_ratio = prior - failure["current_log_target"]
                slack = failure.get("bound_slack", 1e-6)
                upper_ratio = unit_ratio + log_bound + slack
                row.update(
                    screenable=True,
                    cuts=cuts.tolist(),
                    log_bound=log_bound,
                    bound_group=group,
                    log_upper_ratio=upper_ratio,
                    slack=slack,
                    unit_would_reject=bool(log_uniform >= unit_ratio),
                    observation_would_reject=bool(log_uniform >= upper_ratio),
                    rejection_margin=float(log_uniform - upper_ratio),
                )
            rows.append(row)
    result = clean(
        dict(
            purpose=saved["purpose"],
            provenance={k: v for k, v in source.items() if k != "source_files"},
            fits=fit_rows,
            failures=rows,
            summary=dict(
                fits=len(saved["tasks"]),
                missing=sum(r.get("error") == "missing task" for r in fit_rows),
                failures=len(rows),
                screenable=sum(r["screenable"] for r in rows),
                observation_would_reject=sum(
                    bool(r["observation_would_reject"]) for r in rows
                ),
            ),
        )
    )
    write_json(Path(output), result)
    return result


def main():
    """Freeze the diagnostic replay, run its worker, then score saved failures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("fit", "score", "all"), default="all")
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-pruning-posterior"
    )
    args = parser.parse_args()
    if args.stage != "score":
        source = audit_source()
        case = cases("benchmark")[0]
        controls = dict(nchains=2, nsteps=1500, burnin=300, thin=1)
        identity = digest(
            dict(
                case=case,
                controls=controls,
                seed=483022,
                source=source,
                bound_policy="unit_only",
            )
        )
        task = dict(
            id="balanced_first_two/unit_only",
            backend="pruning",
            case=case,
            controls=controls,
            seed=483022,
            identity=identity,
            bound_policy="unit_only",
            path=str((args.cache / f"{identity}.json").resolve()),
        )
        write_json(
            args.manifest,
            dict(
                purpose=(
                    "First two balanced streams; observation bound disabled; "
                    "numerical stops retained."
                ),
                provenance=source,
                tasks=[task],
            ),
        )
        with ProcessPoolExecutor(
            max_workers=1, mp_context=multiprocessing.get_context("spawn")
        ) as pool:
            print(pool.submit(unit_bound_task, task).result(), flush=True)
    if args.stage != "fit":
        print(json.dumps(score(args.manifest, args.output)["summary"], indent=2))


if __name__ == "__main__":
    main()
