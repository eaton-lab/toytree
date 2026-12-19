"""Summarize fresh-process category scaling without hiding individual runs."""

import json
from pathlib import Path
from statistics import median

root = Path(__file__).parent
rows = [
    json.loads(line) for line in (root / "benchmark.jsonl").read_text().splitlines()
]
assert len(rows) == 24 and not any("failure" in r or r["warnings"] for r in rows)
summary = []
for n in [30, 100]:
    for k in [1, 2, 4]:
        selected = [
            r
            for r in rows
            if r["taxa"] == n and r["categories"] == k and r["repetition"] > 0
        ]
        summary.append(
            dict(
                taxa=n,
                categories=k,
                likelihood_seconds=median(r["likelihood_seconds"] for r in selected),
                gradient_seconds=median(r["gradient_seconds"] for r in selected),
                peak_mib=median(r["peak_rss_kib"] for r in selected) / 1024,
            )
        )
(root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
