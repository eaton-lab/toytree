"""Summarize saved recovery outcomes, timing repetitions, and provenance."""

import hashlib
import json
import platform
import statistics
from collections import Counter
from pathlib import Path

base = Path(__file__).parent
study = json.loads((base / "study.json").read_text())
bench = [
    json.loads(line) for line in (base / "benchmark.jsonl").read_text().splitlines()
]
summary = dict(study={}, benchmarks=[])
for family in ["JC69", "HKY85", "HKY85+G", "GTR+G"]:
    rows = [r for r in study if r["generating"] == family]
    summary["study"][family] = dict(
        comparisons=len(rows),
        failures=sum("failure" in r for r in rows),
        winners={
            key: dict(Counter(r["winners"][key] for r in rows if "winners" in r))
            for key in ["AIC", "AICc", "BIC"]
        },
    )
fits = [fit for row in study for fit in row.get("comparison", [])]
summary["candidate_fits"] = len(fits)
summary["failed_fits"] = sum(not r["success"] for r in fits)
summary["boundary_fits"] = sum(bool(r["at_bound"]) for r in fits)
summary["locally_flat_fits"] = sum(bool(r["locally_flat"]) for r in fits)
for n in [4, 30]:
    rows = [r for r in bench if r["taxa"] == n and r["repetition"] > 0]
    good = [r for r in rows if "failure" not in r]
    summary["benchmarks"].append(
        dict(
            taxa=n,
            repetitions=len(rows),
            failures=len(rows) - len(good),
            incomplete=sum(not r["complete"] for r in good),
            median_seconds=statistics.median(r["seconds"] for r in good)
            if good
            else None,
            peak_rss_mib=max(r["peak_rss_kib"] for r in good) / 1024 if good else None,
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
paths = list(base.glob("*.py")) + [
    base / "reference.R",
    Path("toytree/infer/src/likelihood/sequence_comparison.py"),
    Path("tests/infer/test_sequence_comparison.py"),
]
env = dict(
    platform=platform.platform(),
    python=bench[0]["python"],
    numpy=bench[0]["numpy"],
    scipy=bench[0]["scipy"],
    threads=bench[0]["threads"],
    sha256={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
)
(base / "environment.json").write_text(json.dumps(env, indent=2) + "\n")
print(json.dumps(summary, indent=2))
