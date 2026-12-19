"""Replay stopped balanced-tree proposals and probe bounded numerical refinement.

The first two chain streams match the four-chain benchmark. Alternatively,
--saved-proposals evaluates previously recorded stops using the current source,
without replaying a chain. Neither mode replaces a benchmark fit or failure.
"""

import argparse
import copy
import hashlib
import json
from pathlib import Path

import numpy as np

from toytree.pcm.src.threshold._threshold_model import cuts_from_log_gaps
from validation.pcm_inference.compare_threshold_samplers import clean
from validation.pcm_inference.research.threshold import (
    _threshold_pruning_sampler as sampler,
)
from validation.pcm_inference.run_validation import write_json
from validation.pcm_inference.threshold_pruning_posterior_study import (
    make_model,
    provenance,
)

HERE = Path(__file__).resolve().parent


def main():
    """Replay two failed chains, then test each stopped proposal separately."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=HERE / "cache-v1-pruning-posterior/benchmark.json",
    )
    parser.add_argument(
        "--output",
        type=Path,
    )
    parser.add_argument(
        "--saved-proposals",
        type=Path,
        help="Evaluate saved proposals on current source without replaying chains.",
    )
    args = parser.parse_args()
    source = provenance()
    if args.saved_proposals:
        saved = json.loads(args.saved_proposals.read_text())
        task = dict(case=saved["case"], seed=saved["seed"])
        failures = saved["failures"]
        output = (
            args.output or HERE / "results-threshold-tail-refinement-proposals.json"
        )
        if output.resolve() == args.saved_proposals.resolve():
            raise ValueError("Use a distinct output to preserve the historical audit.")
    else:
        manifest = json.loads(args.manifest.read_text())
        if source["source_sha256"] != manifest["provenance"]["source_sha256"]:
            raise ValueError("Replay requires the original numerical source.")
        task = next(
            t
            for t in manifest["tasks"]
            if t["case"]["id"].endswith("/0") and t["backend"] == "pruning"
        )
        failures = []
        output = args.output or HERE / "results-pruning-posterior-stop-audit.json"
    model, _ = make_model(task["case"])
    original = sampler._evaluate

    def record_failure(model, logs, quadrature):
        try:
            return original(model, logs, quadrature)
        except Exception as exc:
            failures.append(dict(logs=logs.tolist(), error=str(exc)))
            raise

    fit = None
    if not args.saved_proposals:
        sampler._evaluate = record_failure
        try:
            fit = sampler.sample_pruning_chains(
                model,
                **dict(task["controls"], nchains=2),
                seed=task["seed"],
                quadrature=dict(max_seconds=10, max_memory_mb=256),
                max_seconds=180,
            )
        finally:
            sampler._evaluate = original
    audit = []
    for failure in failures:
        fixed = copy.copy(model)
        fixed.free_thresholds = False
        fixed.fixed_thresholds = cuts_from_log_gaps(failure["logs"])
        rows, fits = [], []
        # Separate greater resolution from wider coordinates and kernel bands.
        for controls in (
            {},
            dict(max_order=64, max_evaluations=24),
            dict(panel_width=2, max_order=64, max_evaluations=24),
            dict(initial_tail_sd=20.0),
        ):
            result = sampler.adaptive_prune_threshold(
                fixed,
                max_seconds=10,
                max_memory_mb=256,
                **controls,
            )
            fits.append(result["result"])
            columns = [
                "order",
                "tail_sd",
                "log_likelihood",
                "loglik_change",
                "probability_change",
                "moment_change",
                "log_relative_tail_proxy",
                "max_kernel_mass_error",
                "max_normalization_residual",
                "passed",
                "tail_ok",
                "domain_resolved",
                "refinement",
            ]
            evaluations = (
                result["evaluations"].reindex(columns=columns).to_dict("records")
            )
            rows.append(
                dict(
                    controls=controls,
                    stable=result["stable"],
                    reason=result["reason"],
                    seconds=result["seconds"],
                    evaluations=evaluations,
                )
            )
        # Compare all ancestral categories/moments as well as the likelihood
        # with the independently initialized wider-domain run. This is a
        # numerical cross-check, not an independent statistical reference.
        wider = fits[-1]
        for row, evaluated in zip(rows, fits):
            if evaluated is None or wider is None:
                row["matches_wider_run"] = False
                continue
            delta = dict(
                loglik=abs(evaluated.log_likelihood - wider.log_likelihood),
                probability=float(
                    np.max(
                        np.abs(
                            np.asarray(evaluated.ancestral.probabilities.tolist())
                            - np.asarray(wider.ancestral.probabilities.tolist())
                        )
                    )
                ),
                moment=float(
                    np.max(
                        np.abs(
                            evaluated.ancestral[["mean", "sd"]].to_numpy()
                            - wider.ancestral[["mean", "sd"]].to_numpy()
                        )
                    )
                )
                / model.priors["root_sd"],
            )
            row["wider_run_differences"] = delta
            row["matches_wider_run"] = bool(
                row["stable"]
                and rows[-1]["stable"]
                and delta["loglik"] <= 1e-6
                and delta["probability"] <= 1e-6
                and delta["moment"] <= 1e-5
            )
        audit.append(
            dict(
                logs=failure["logs"],
                original_stop_error=failure.get("error"),
                refinements=rows,
            )
        )
    result = dict(
        case=task["case"],
        seed=task["seed"],
        provenance={k: v for k, v in source.items() if k != "source_files"},
        audit_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        purpose=(
            "Evaluate saved proposals on current source; no benchmark fits replaced."
            if args.saved_proposals
            else "Replay two stopped chains and probe failures; no fits replaced."
        ),
        mode="saved_proposals" if args.saved_proposals else "chain_replay",
        previous_provenance=saved["provenance"] if args.saved_proposals else None,
        replay_chain_diagnostics=fit.chain_diagnostics.to_dict("records")
        if fit
        else None,
        failures=audit,
    )
    write_json(output, clean(result))
    for row in audit:
        print(
            row["logs"],
            [(p["controls"], p["stable"], p["reason"]) for p in row["refinements"]],
            flush=True,
        )


if __name__ == "__main__":
    main()
