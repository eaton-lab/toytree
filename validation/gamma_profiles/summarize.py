"""Summarize measured profile timings and implementation provenance."""

import hashlib
import json
import platform
import statistics
from pathlib import Path

root = Path(__file__).parent
rows = [
    json.loads(line) for line in (root / "benchmark.jsonl").read_text().splitlines()
]
summary = []
for n in [4, 30]:
    selected = [r for r in rows if r["taxa"] == n and r["repetition"] > 0]
    failures = [r for r in selected if "failure" in r]
    passed = [r for r in selected if "failure" not in r]
    summary.append(
        dict(
            taxa=n,
            sites=1000,
            grid_points=5,
            failures=failures,
            median_seconds=statistics.median(r["seconds"] for r in passed)
            if passed
            else None,
            peak_mib=max(r["peak_rss_kib"] for r in passed) / 1024 if passed else None,
        )
    )
(root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
paths = [
    "toytree/infer/src/likelihood/sequence_profile.py",
    "toytree/infer/src/likelihood/sequence_tree.py",
    "toytree/infer/src/models/site_rates.py",
    "toytree/infer/src/likelihood/_sequence_parameters.py",
]
(root / "environment.json").write_text(
    json.dumps(
        dict(
            platform=platform.platform(),
            sources={
                p: hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in paths
            },
        ),
        indent=2,
    )
    + "\n"
)
print(json.dumps(summary, indent=2))
