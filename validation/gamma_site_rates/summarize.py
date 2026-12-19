"""Summarize measured repetitions and record the implementation environment."""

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
    for mode in ["homogeneous", "fixed", "estimated"]:
        selected = [
            r
            for r in rows
            if r["taxa"] == n and r["mode"] == mode and r["repetition"] > 0
        ]
        summary.append(
            dict(
                taxa=n,
                sites=1000,
                mode=mode,
                median_seconds=statistics.median(r["seconds"] for r in selected),
                peak_mib=max(r["peak_rss_kib"] for r in selected) / 1024,
            )
        )
(root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
files = [
    "toytree/infer/src/models/site_rates.py",
    "toytree/infer/src/likelihood/sequence_tree.py",
    "toytree/infer/src/likelihood/_sequence_parameters.py",
    "toytree/infer/src/models/nucleotide_model.py",
]
(root / "environment.json").write_text(
    json.dumps(
        dict(
            platform=platform.platform(),
            processor=platform.processor(),
            sources={
                f: hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in files
            },
        ),
        indent=2,
    )
    + "\n"
)
