"""Summarize retained study and fresh-process benchmark results."""

import hashlib
import json
import platform
import statistics
from pathlib import Path

base = Path(__file__).parent
study = json.loads((base / "study.json").read_text())
bench = [
    json.loads(line) for line in (base / "benchmark.jsonl").read_text().splitlines()
]
summary = dict(study={}, benchmarks=[])
for mode in ["F81", "TN93", "GTR", "GTR_gamma"]:
    good = [r for r in study if r["mode"] == mode and "failure" not in r]
    summary["study"][mode] = {
        key: [min(r[key] for r in good), max(r[key] for r in good)]
        for key in ["frequency_mae", "rate_mae", "length_mae"]
    }
    if mode.endswith("gamma"):
        summary["study"][mode]["fitted_alpha"] = [r["fitted_alpha"] for r in good]
    for n in [6, 30]:
        rows = [
            r for r in bench if r["mode"] == mode and r["taxa"] == n and r["repetition"]
        ]
        good = [r for r in rows if "failure" not in r]
        summary["benchmarks"].append(
            dict(
                mode=mode,
                taxa=n,
                failures=len(rows) - len(good),
                median_seconds=statistics.median(r["seconds"] for r in good)
                if good
                else None,
                peak_rss_mib=max(r["peak_rss_kib"] for r in good) / 1024
                if good
                else None,
            )
        )
summary["study_failures"] = [r for r in study if "failure" in r]
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
files = (
    list(base.glob("*.py"))
    + [base / "reference.R"]
    + [
        Path("toytree/infer/src") / name
        for name in [
            "_sequence_parameters.py",
            "sequence_tree.py",
            "sequence_profile.py",
            "sequence_workflow.py",
        ]
    ]
)
env = dict(
    platform=platform.platform(),
    processor=platform.processor(),
    python=bench[0]["python"],
    numpy=bench[0]["numpy"],
    scipy=bench[0]["scipy"],
    threads=bench[0]["threads"],
    source_sha256={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
)
(base / "environment.json").write_text(json.dumps(env, indent=2) + "\n")
print(json.dumps(summary, indent=2))
