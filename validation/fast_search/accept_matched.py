"""Assess every predeclared fast/reference workload; do not certify global parity.

Run after check_complete. Missing standard-route timings stay in that record,
while this report evaluates the separately specified fast/phangorn gate.
"""

import json
import math
import sys
from pathlib import Path

base = Path(sys.argv[1])
checked = json.loads((base / "checked-summary.json").read_text())
metadata = json.loads((base / "implementation.json").read_text())
cases = json.loads(Path(metadata["manifest"]).read_text())
repetitions = metadata["repetitions"]
rows = []
for case in cases:
    dataset = case["dataset"]
    group = [row for row in checked["rows"] if row["dataset"] == dataset]
    valid = {}
    for mode in ("fast", "phangorn"):
        valid[mode] = [
            row for row in group if row["mode"] == mode and row.get("success")
        ]
    complete = all(len(valid[mode]) == repetitions for mode in valid)
    row = dict(dataset=dataset, complete=complete)
    if complete:
        import statistics

        medians = {
            mode: statistics.median(r["seconds"] for r in values)
            for mode, values in valid.items()
        }
        row["median_seconds"] = medians
        row["ratio"] = medians["fast"] / medians["phangorn"]
        differences = []
        for fast in valid["fast"]:
            reference = next(r for r in valid["phangorn"] if r["rep"] == fast["rep"])
            difference = fast["independent_score"] - reference["independent_score"]
            differences.append(difference)
        row["minimum_score_difference"] = min(differences)
        row["quality_ok"] = all(
            f["independent_score"]
            >= r["independent_score"] - (1e-6 + 1e-10 * abs(r["independent_score"]))
            for f in valid["fast"]
            for r in valid["phangorn"]
        )
    rows.append(row)
complete = all(row["complete"] for row in rows)
ratios = [row["ratio"] for row in rows if row["complete"]]
geomean = math.exp(sum(map(math.log, ratios)) / len(ratios)) if complete else None
maximum = max(ratios) if complete else None
report = dict(
    rows=rows,
    complete=complete,
    geomean_ratio=geomean,
    maximum_ratio=maximum,
    timing_gate=complete and repetitions == 5 and geomean <= 1.2 and maximum <= 1.5,
    quality_gate=complete and all(row["quality_ok"] for row in rows),
    parity_established=False,
    note=(
        "Primary timing and score gates only; recovery, empirical and long-site "
        "controls remain separate."
    ),
)
(base / "matched-gates.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
