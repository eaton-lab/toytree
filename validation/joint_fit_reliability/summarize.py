"""Summarize saved outcomes without dropping failed or timed-out cases."""

import json
from collections import Counter
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent
lines = ["# Recorded results", ""]


def read(name):
    """Read a recorded case."""
    return json.loads((BASE / f"{name}.json").read_text())


def status(row):
    """Distinguish successful, rejected, and unfinished cases."""
    if "error" not in row:
        return "verified"
    return "timed out (300 s)" if "timed out" in row["error"] else "rejected"


neighbors = {}
for implementation in ("legacy", "current"):
    rows = [
        row
        for first in range(0, 54, 9)
        for row in read(f"neighbors-{implementation}-{first}")["neighbors"]
    ]
    assert len(rows) == 54
    neighbors[implementation] = {r["neighbor"]: r for r in rows}
    good = sum("error" not in r for r in rows)
    lines.append(f"- {implementation}: {good}/54 neighbor fits verified.")
    reasons = Counter()
    for row in rows:
        diag = row.get("diagnostics") or {}
        if "error" in row:
            failed = diag.get("legacy_failures", diag.get("attempts", []))
            reasons.update(set(r for a in failed for r in a.get("reasons", [])))
    lines.append(f"  Rejected-fit reason counts: {dict(reasons)}.")

shared = [
    abs(row["log_likelihood"] - neighbors["current"][i]["log_likelihood"])
    for i, row in neighbors["legacy"].items()
    if "error" not in row and "error" not in neighbors["current"][i]
]
assert max(shared, default=0) < 1e-7
lines += [
    "",
    f"The {len(shared)} neighbors verified by both versions differ by at most "
    f"{max(shared, default=0):.3g} log-likelihood units on independent rescoring.",
    "",
    "| Recovery case | Outcome | Log likelihood |",
    "| --- | --- | ---: |",
]
for name in ("initial60-legacy", "initial60-current", "endpoint-refit-current"):
    row = read(name)
    score = row.get("log_likelihood")
    lines.append(f"| {name} | {status(row)} | {score if score is not None else '—'} |")
for implementation in ("legacy", "current"):
    row = read(f"endpoint-{implementation}")
    lines.append(
        f"| 30-tip search, {implementation} | {row.get('stop', status(row))} | "
        f"{row.get('log_likelihood', '—')} |"
    )

lines += [
    "",
    "## Broader cases",
    "",
    "These coverage-run timings include concurrent jobs; they are not benchmarks.",
    "",
    "| Tips | Shape | Start | Outcome | Seconds |",
    "| ---: | --- | --- | --- | ---: |",
]
for n in (30, 60, 100):
    for shape in ("balanced", "ladder"):
        for wrong in (0, 1):
            row = read(f"broad-{n}-{shape}-{wrong}")
            seconds = f"{row['seconds']:.2f}" if "seconds" in row else "≥300"
            lines.append(
                f"| {n} | {shape} | {'random' if wrong else 'correct topology'} | "
                f"{status(row)} | {seconds} |"
            )

lines += [
    "",
    "## Isolated performance measurements",
    "",
    "Medians of three measured repetitions after one warm-up; fresh process per run.",
    "All cases have 500 sites. RSS is median whole-process peak memory.",
    "Failed fits are not treated as successful timing comparisons.",
    "",
    "| Tips | Gamma | Version | Verified | Median seconds | Median peak MiB |",
    "| ---: | --- | --- | ---: | ---: | ---: |",
]
comparisons = []
for n in (30, 100):
    for gamma in (0, 1):
        versions = {}
        for impl in ("legacy", "current"):
            rows = [read(f"benchmark-{n}-{gamma}-{impl}-{i}") for i in (1, 2, 3)]
            versions[impl] = rows
            good = sum("error" not in r for r in rows)
            seconds = (
                median([r["seconds"] for r in rows])
                if all("seconds" in r for r in rows)
                else None
            )
            memory = (
                median([r["peak_mib"] for r in rows])
                if all("peak_mib" in r for r in rows)
                else None
            )
            lines.append(
                f"| {n} | {bool(gamma)} | {impl} | {good}/3 | "
                f"{f'{seconds:.3f}' if seconds is not None else 'unfinished'} | "
                f"{f'{memory:.1f}' if memory is not None else 'unfinished'} |"
            )
        if all("error" not in r for rows in versions.values() for r in rows):
            old, new = versions["legacy"], versions["current"]
            delta = max(
                abs(a["log_likelihood"] - b["log_likelihood"]) for a, b in zip(old, new)
            )
            assert delta < 1e-7
            ratio = median(r["seconds"] for r in new) / median(
                r["seconds"] for r in old
            )
            oldcalls = median(r["evaluations"] for r in old)
            newcalls = median(r["evaluations"] for r in new)
            comparisons.append(
                f"\n{n} tips, gamma={bool(gamma)}: runtime change "
                f"{(ratio - 1) * 100:+.1f}%; "
                f"likelihood evaluations {oldcalls:g} → {newcalls:g}; "
                f"maximum rescored likelihood difference {delta:.3g}.\n"
            )

lines.extend(comparisons)
(BASE / "RESULTS.md").write_text("\n".join(lines) + "\n")
print("Wrote RESULTS.md")
