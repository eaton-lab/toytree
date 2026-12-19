"""Summarize measured repetitions and retain explicit numerical differences."""

import json
from pathlib import Path
from statistics import median

import numpy as np

root = Path(__file__).parent
rows = [
    json.loads(line) for line in (root / "benchmark.jsonl").read_text().splitlines()
]
summary = []
for n in (30, 100):
    for mode in ("fixed", "joint"):
        versions = {}
        for version in ("reference", "current"):
            measured = [
                r
                for r in rows
                if r["taxa"] == n
                and r["mode"] == mode
                and r["version"] == version
                and r["repetition"] > 0
            ]
            if len(measured) != 3 or any("failure" in r for r in measured):
                raise RuntimeError(f"Incomplete benchmark: {n}, {mode}, {version}")
            versions[version] = dict(
                seconds=median(r["seconds"] for r in measured),
                peak_mib=median(r["peak_rss_kib"] for r in measured) / 1024,
                evaluations=median(r["evaluations"] for r in measured),
            )
        reference = next(
            r
            for r in rows
            if r["taxa"] == n
            and r["mode"] == mode
            and r["version"] == "reference"
            and r["repetition"] == 1
        )
        current = next(
            r
            for r in rows
            if r["taxa"] == n
            and r["mode"] == mode
            and r["version"] == "current"
            and r["repetition"] == 1
        )
        summary.append(
            dict(
                taxa=n,
                mode=mode,
                **versions,
                reduction_percent=100
                * (
                    1
                    - versions["current"]["seconds"] / versions["reference"]["seconds"]
                ),
                likelihood_difference=current["log_likelihood"]
                - reference["log_likelihood"],
                max_parameter_difference=float(
                    np.max(
                        np.abs(
                            np.array(current["parameters"]) - reference["parameters"]
                        )
                    )
                ),
            )
        )
(root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
