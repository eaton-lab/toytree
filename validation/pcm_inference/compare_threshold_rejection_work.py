"""Compare saved threshold draws and quadrature work before/after screening.

No fitting or scoring reference integrals occurs here. Incomplete fits remain
visible but cannot supply a complete-trajectory equality claim. Differences in
wall time are descriptive; quadrature counts measure actual avoided work.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from validation.pcm_inference.run_validation import write_json

HERE = Path(__file__).resolve().parent


def compare(cache, output, suites=("one", "multi", "benchmark")):
    """Compare identified cache records under identical data, seeds and controls."""
    rows, sources = [], {}
    for suite in suites:
        old = json.loads((cache / f"tail-{suite}.json").read_text())
        new = json.loads((cache / f"bounds-{suite}.json").read_text())
        sources[suite] = {
            "before": old["provenance"]["source_sha256"],
            "after": new["provenance"]["source_sha256"],
        }
        previous = {task["id"]: task for task in old["tasks"]}
        for task in new["tasks"]:
            if not task["backend"].startswith("pruning"):
                continue
            before = previous[task["id"]]
            if any(task[key] != before[key] for key in ("case", "controls", "seed")):
                raise ValueError(
                    "Comparison requires identical data, controls and seeds."
                )
            paths = [Path(before["path"]), Path(task["path"])]
            records = []
            for selected, path in zip((before, task), paths):
                record = json.loads(path.read_text()) if path.exists() else None
                if record and record["identity"] != selected["identity"]:
                    raise ValueError("Comparison cache identity mismatch.")
                records.append(record)
            a, b = records
            row = dict(
                task=task["id"],
                suite=suite,
                backend=task["backend"],
                before_complete=bool(a and a["complete"]),
                after_complete=bool(b and b["complete"]),
                missing=any(r is None for r in records),
                identical_arrays=None,
            )
            for label, record in zip(("before", "after"), records):
                if record:
                    diagnostics = record.get("chain_diagnostics") or []
                    row[label + "_inner_evaluations"] = sum(
                        d["inner_evaluations"] for d in diagnostics
                    )
                    row[label + "_seconds"] = record["seconds"]
            if b:
                diagnostics = b.get("chain_diagnostics") or []
                row.update(
                    observation_bound_rejections=sum(
                        d.get("observation_bound_rejections", 0) for d in diagnostics
                    ),
                    integration_calls=sum(
                        d.get("integration_calls", 0) for d in diagnostics
                    ),
                    failures=[d["failure"] for d in diagnostics if d.get("failure")],
                )
            arrays_present = all(path.with_suffix(".npz").exists() for path in paths)
            if row["before_complete"] and row["after_complete"] and not arrays_present:
                raise ValueError("Complete comparison is missing saved arrays.")
            if arrays_present:
                with (
                    np.load(paths[0].with_suffix(".npz")) as x,
                    np.load(paths[1].with_suffix(".npz")) as y,
                ):
                    if set(x.files) != set(y.files):
                        raise ValueError("Saved posterior quantities do not match.")
                    # Identical controls give the same retained-iteration schedule.
                    # Compare only shared finite draws after a resource stop.
                    common = np.isfinite(x["logs"]).all(axis=-1) & np.isfinite(
                        y["logs"]
                    ).all(axis=-1)
                    row["common_retained_draws"] = int(common.sum())
                    row["common_prefix_arrays_equal"] = (
                        {
                            key: bool(np.array_equal(x[key][common], y[key][common]))
                            for key in x.files
                        }
                        if common.any()
                        else None
                    )
                    if row["before_complete"] and row["after_complete"]:
                        row["identical_arrays"] = {
                            key: bool(np.array_equal(x[key], y[key])) for key in x.files
                        }
                        row["work_reduction_fraction"] = (
                            1
                            - row["after_inner_evaluations"]
                            / row["before_inner_evaluations"]
                        )
            rows.append(row)
    references = [r for r in rows if r["suite"] != "benchmark"]
    regular = [r for r in references if r["backend"] == "pruning"]
    complete = all(r["before_complete"] and r["after_complete"] for r in references)
    result = dict(
        sources=sources,
        comparison_source_sha256=hashlib.sha256(
            Path(__file__).read_bytes()
        ).hexdigest(),
        comparisons=rows,
        summary=dict(
            reference_comparisons=len(references),
            all_reference_arrays_identical=bool(
                references
                and complete
                and all(all(r["identical_arrays"].values()) for r in references)
            ),
            regular_reference_work_reduction=(
                1
                - sum(r["after_inner_evaluations"] for r in regular)
                / sum(r["before_inner_evaluations"] for r in regular)
                if regular and complete
                else None
            ),
            regular_reference_observation_rejections=sum(
                r.get("observation_bound_rejections", 0) for r in regular
            ),
            missing=sum(r["missing"] for r in rows),
        ),
    )
    write_json(output, result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-pruning-posterior"
    )
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    print(json.dumps(compare(arguments.cache, arguments.output)["summary"], indent=2))
