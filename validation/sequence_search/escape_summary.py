"""Check saved escape-study accounting and compare to the exhaustive reference."""

import json
from pathlib import Path

import numpy as np

base = Path(__file__).parent
rows = json.loads((base / "escape_study.json").read_text())
studies = [
    json.loads(line) for line in (base / "reliability.jsonl").read_text().splitlines()
]
case = next(
    c
    for c in studies
    if c["taxa"] == 6
    and c["shape"] == "unbalanced"
    and c["scenario"] == "short_gamma"
    and c["seed"] == 29
)
reference = max(r["log_likelihood"] for r in case["exhaustive"])
summary = []
for name in dict.fromkeys(row["case"] for row in rows):
    results = {r["strategy"]: r for r in rows if r["case"] == name}
    assert set(results) == {"screen", "audit", "perturb"}
    result = results["perturb"]
    assert result["proposals"] <= 2000
    assert result["full_refits"] <= 200
    assert result["full_refits"] == sum(r["full_refits"] for r in result["attempts"])
    assert result["proposals"] == sum(r["proposals"] for r in result["attempts"])
    assert np.all(np.diff([r["best_log_likelihood"] for r in result["attempts"]]) >= 0)
    row = dict(
        case=name,
        screen_score=results["screen"]["log_likelihood"],
        audit_gain=results["audit"]["log_likelihood"]
        - results["screen"]["log_likelihood"],
        perturbation_gain=result["log_likelihood"]
        - results["screen"]["log_likelihood"],
        proposals=result["proposals"],
        full_refits=result["full_refits"],
        attempts=len(result["attempts"]),
        complete=result["complete"],
        stop_reason=result["stop_reason"],
    )
    if name == "6-tip-local-optimum":
        row["exhaustive_reference_score"] = reference
        row["exhaustive_gap"] = reference - result["log_likelihood"]
        assert abs(row["exhaustive_gap"]) < 1e-6
    summary.append(row)
(base / "escape_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
