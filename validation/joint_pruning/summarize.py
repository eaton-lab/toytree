"""Validate paired outputs and report uninstrumented complete-fit costs."""

import json
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent


def read(name):
    """Read a saved fresh-process result."""
    return json.loads((BASE / (name + ".json")).read_text())


def equal(a, b):
    """Require exact fitted lengths and independently rescored likelihoods."""
    assert not a.get("error") and not b.get("error")
    assert a["verification_passed"] and b["verification_passed"]
    for field in ["tree", "log_likelihood", "projected_gradient", "failed_starts"]:
        assert a[field] == b[field], field


def outcome(row):
    """Keep timeout summaries readable; retain full errors in raw records."""
    if not row.get("error"):
        assert row["verification_passed"]
        return f'passed in {row["seconds"]:.2f} seconds'
    if "timed out" in row["error"]:
        return "unfinished at the 300-second process limit"
    return row["error"][:240] + " (see raw JSON)"


lines = [
    "# Joint-pruning results",
    "",
    "Medians of three fresh-process fits after one warm-up; 500 sites.",
    "Both versions include the preceding verification cache.",
    "",
    "| Tips | Gamma | Before seconds | After seconds | Faster | "
    "Before MiB | After MiB |",
    "| ---: | --- | ---: | ---: | ---: | ---: | ---: |",
]
summary = []
for n in (30, 100):
    for gamma in (0, 1):
        a = [read(f"bench-{n}-{gamma}-before-{i}") for i in (1, 2, 3)]
        b = [read(f"bench-{n}-{gamma}-after-{i}") for i in (1, 2, 3)]
        for left, right in zip(a, b):
            equal(left, right)
        before, after = [median(r["seconds"] for r in rows) for rows in (a, b)]
        memory = [median(r["peak_mib"] for r in rows) for rows in (a, b)]
        speed = 100 * (1 - after / before)
        lines.append(
            f"| {n} | {bool(gamma)} | {before:.3f} | {after:.3f} | "
            f"{speed:.1f}% | {memory[0]:.1f} | {memory[1]:.1f} |"
        )
        summary.append(
            dict(
                tips=n,
                gamma=bool(gamma),
                before=before,
                after=after,
                percent_faster=speed,
                memory=memory,
            )
        )
abl = [read(f"ablation-{i}") for i in (1, 2, 3)]
for i, r in enumerate(abl, 1):
    equal(r, read(f"bench-100-1-after-{i}"))
norm = median(r["seconds"] for r in abl)
both = summary[-1]["after"]
lines += [
    "",
    "All paired benchmark fits retain exact fitted trees, likelihoods,",
    "projected gradients, and failed-start records.",
    "",
    f"Normalization alone: {norm:.3f} s; both changes: {both:.3f} s.",
    f"Forward reuse saves a further {100*(1-both/norm):.1f}% on this workload.",
    "",
    "## Long, unbalanced cases",
    "",
    "Single paired 2,000-site gamma fits, with a 300-second cap per process.",
    "These are stress checks, not repeated speed estimates.",
    "",
]
for n in (30, 60):
    a, b = [read(f"hard-{n}-{kind}") for kind in ("before", "after")]
    if not a.get("error") and not b.get("error"):
        equal(a, b)
        lines.append(
            f'- {n} tips: {a["seconds"]:.2f} → {b["seconds"]:.2f} seconds; '
            'identical fitted tree and likelihood.'
        )
    else:
        for kind, row in [("before", a), ("after", b)]:
            lines.append(f"- {n} tips, {kind}: {outcome(row)}")
lines += [
    "",
    "## Previously timed-out fits",
    "",
    "Exact seed-29 replays of the earlier 60-tip, 2,000-site gamma cases.",
    "These are fixed-topology fits; no topology-search claim is implied.",
    "",
]
for wrong in (0, 1):
    row = read(f"recovery-60-{wrong}")
    lines.append(f"- Random-topology start {bool(wrong)}: {outcome(row)}.")
lines += [
    "",
    "Unsuccessful or capped cases are not evidence of convergence.",
    "Peak process memory includes the independent verification cache, so it",
    "need not increase by the temporary forward-cache allocation.",
    "These measurements do not establish global optimality or universal scaling.",
]
(BASE / "RESULTS.md").write_text("\n".join(lines) + "\n")
(BASE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print("\n".join(lines))
