"""Audit the finite-start selection fix against saved confirmation fits.

This is a narrow replay of optimizer selection, not a refit or a claim that
arbitrary numerical changes leave old studies valid. All earlier optimizer
scores must be finite and every selected score/status must match the cache.
"""

import argparse
import hashlib
import inspect
import json
from pathlib import Path

import numpy as np

from toytree.pcm.src.discrete._ctmc_fit import select_rate_start
from validation.pcm_inference.run_validation import provenance, write_json


def main():
    """Read fixed-provenance cached starts and persist the selection audit."""
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report", type=Path, default=here / "results-hidden-confirmation.json"
    )
    parser.add_argument("--cache", type=Path, default=here / "cache-v1")
    parser.add_argument(
        "--output", type=Path, default=here / "results-hidden-selection-audit.json"
    )
    args = parser.parse_args()
    report = json.loads(args.report.read_text())
    config = report["config"]
    records = []
    for path in args.cache.glob("*.json"):
        record = json.loads(path.read_text())
        task = record.get("task", {})
        if (
            task.get("suite") != "hidden"
            or task.get("ntips") != config["ntips"]
            or task.get("provenance") != report["provenance"]
        ):
            continue
        expected_seed = int.from_bytes(
            hashlib.sha256(f"{config['seed']}/{task['id']}".encode()).digest()[:8],
            "little",
        )
        if task["seed"] == expected_seed:
            records.append(record)
    expected = sum(entry["n"] for entry in report["summaries"].values())
    if len(records) != expected:
        raise RuntimeError(f"Expected {expected} saved tasks, found {len(records)}.")
    nonfinite, mismatches, total_starts = 0, 0, 0
    for record in records:
        starts = record["optimizer_starts"]
        total_starts += len(starts)
        nonfinite += sum(
            s["log_likelihood"] is None or not np.isfinite(s["log_likelihood"])
            for s in starts
        )
        if nonfinite:
            raise RuntimeError(
                "Nonfinite cached scores require a full fit revalidation."
            )
        selected = select_rate_start(starts)
        mismatches += (
            selected["log_likelihood"] != record["log_likelihood"]
            or selected["converged"] != record["converged"]
        )
    result = dict(
        scope="Selection replay only; no likelihood evaluations or refits.",
        reference_report=args.report.name,
        reference_provenance=report["provenance"],
        checked_provenance=provenance(),
        datasets=len(records),
        optimizer_starts=total_starts,
        nonfinite_start_scores=nonfinite,
        selection_mismatches=mismatches,
        selector_sha256=hashlib.sha256(
            inspect.getsource(select_rate_start).encode()
        ).hexdigest(),
    )
    write_json(args.output, result)
    if mismatches:
        raise RuntimeError(f"{mismatches} selections changed; refit affected studies.")
    print(
        f"Audited {len(records)} datasets and {total_starts} starts: "
        "no selections changed."
    )


if __name__ == "__main__":
    main()
