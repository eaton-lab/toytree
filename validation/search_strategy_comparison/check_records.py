"""Check frozen inputs, record coverage, source hashes, and work accounting."""

import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(__file__).parent
frozen = json.loads((BASE / "frozen.json").read_text())
for name, expected in frozen["hashes"].items():
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected, name

records = []
for path in BASE.glob("*.json"):
    row = json.loads(path.read_text())
    if isinstance(row, dict) and "config" in row:
        records.append(row)
keys = [json.dumps(r["config"], sort_keys=True) for r in records]
assert len(keys) == len(set(keys))
assert set(keys) == {json.dumps(c, sort_keys=True) for c in frozen["configs"]}

inputs = defaultdict(set)
stops = defaultdict(Counter)
coverage = defaultdict(Counter)
overshoots = []
no_incumbent = 0
numerical_failures = 0
for row in records:
    c = row["config"]
    if c["strategy"] == "exhaustive":
        continue
    key = (c["n"], c["scenario"], c["seed"], c["start"])
    if "input_hash" in row:
        inputs[key].add(row["input_hash"])
    stops[c["budget"]][row.get("stop", row["status"])] += 1
    numerical_failures += len(row.get("failures", []))
    if row.get("no_incumbent"):
        no_incumbent += 1
        assert row["status"] == "deadline"
        assert row["full_refits"] == 1 and row["proposals"] == 0
    if "score" in row:
        assert math.isfinite(row["score"])
        assert 0 <= row["rf"] <= 1
        assert not row.get("no_incumbent", False)
    if "proposals" in row:
        assert 0 <= row["proposals"] <= row["proposal_limit"]
        assert 0 <= row["full_refits"] <= row["refit_limit"]
    if row["status"] == "deadline":
        assert not row["complete"]
        overshoots.append(row["search_seconds"] - row["time_limit"])
    # Interrupted rows need not include their current attempt; count returned
    # work runs only, where the production report contains all attempted starts.
    if c["budget"] == "work" and c["strategy"] != "single":
        if row["status"] == "returned":
            starts = {r.get("start", r["attempt"]) for r in row["chunks"]}
            coverage[c["strategy"]][len(starts)] += 1
assert len(inputs) == 16
assert all(len(value) == 1 for value in inputs.values())
report = dict(
    records=len(records), source_hashes=len(frozen["hashes"]),
    identical_input_groups=len(inputs), stops=stops,
    no_incumbent_initial_fit_deadlines=no_incumbent,
    numerical_failures=numerical_failures,
    returned_work_start_coverage=coverage,
    max_deadline_overshoot_seconds=max(overshoots, default=0),
)
(BASE / "record-checks.json").write_text(json.dumps(report, indent=2))
print(json.dumps(report, indent=2))
