"""Summarize speed separately from scientific acceptance and consumed work."""

import json
from pathlib import Path

import numpy as np

base = Path(__file__).resolve().parent / "results"
kernels = json.loads((base / "kernels.json").read_text())
lines = ["Kernel milliseconds per evaluation (median of three 100-evaluation batches):"]
for dataset in ("woodmouse", "laurasiatherian"):
    for component in ("pruning", "nni"):
        selected = [
            r
            for r in kernels
            if r["dataset"] == dataset and r["component"] == component
        ]
        reference = next(
            r["median_seconds"] for r in selected if r["mode"] == "reference"
        )
        for r in selected:
            lines.append(
                f'{dataset:16} {component:8} {r["mode"]:10} '
                f'{1000*r["median_seconds"]:.3f} ms; '
                f'{reference/r["median_seconds"]:.2f}x'
            )
lines.append(
    "\nSearch elapsed times (failures remain in the record; not qualified speedups):"
)
for dataset, start, budget in (
    ("woodmouse", "distance", "small"),
    ("laurasiatherian", "73", "large"),
):
    refs = [
        json.loads(p.read_text())
        for p in sorted(base.glob(f"{dataset}-{start}-{budget}-reference-*.json"))
    ]
    for mode in ("reference", "batch", "combined"):
        rows = [
            json.loads(p.read_text())
            for p in sorted(base.glob(f"{dataset}-{start}-{budget}-{mode}-*.json"))
        ]
        for r in rows:
            if r.get("status") != "returned":
                lines.append(f'{dataset} {mode} unfinished: {r.get("status")}')
        returned = [r for r in rows if r.get("status") == "returned"]
        if returned:
            times = [r["seconds"] for r in returned]
            scores = [r["score"] for r in returned]
            checks = [
                (
                    r["topology_id"] == refs[0]["topology_id"]
                    and abs(r["score"] - refs[0]["score"]) < 1e-7
                    and r["stop"] == refs[0]["stop"]
                    and r["complete"] == refs[0]["complete"]
                )
                for r in returned
            ]
            lines.append(
                f'{dataset:16} {mode:10} median={np.median(times):.3f}s; '
                f'stops={[r["stop"] for r in returned]}; '
                f'proposals={[r["proposals"] for r in returned]}; '
                f'refits={[r["full_refits"] for r in returned]}; '
                f'score_range={min(scores):.12f}..{max(scores):.12f}; '
                f'equivalent_endpoint_status={checks}'
            )
(base / "summary.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
