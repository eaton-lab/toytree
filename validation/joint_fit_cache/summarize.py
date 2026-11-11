"""Check saved numerical agreement and summarize complete-fit measurements."""

import json
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent
OLD = BASE.parent / "joint_fit_reliability"


def read(path):
    """Read one saved study result."""
    return json.loads(path.read_text())


prior = {
    r["neighbor"]: r
    for path in OLD.glob("neighbors-current-*.json")
    for r in read(path)["neighbors"]
}
rows = [r for path in BASE.glob("neighbors-*.json") for r in read(path)["neighbors"]]
assert len(rows) == 54 and all("error" not in r for r in rows)
error = max(
    abs(r["log_likelihood"] - prior[r["neighbor"]]["log_likelihood"]) for r in rows
)
assert error < 1e-7
assert all(r["tree"] == prior[r["neighbor"]]["tree"] for r in rows)
initial = read(BASE / "initial60.json")
assert (
    initial["log_likelihood"] == read(OLD / "initial60-current.json")["log_likelihood"]
)
search = read(BASE / "search30.json")
reference_search = read(OLD / "endpoint-current.json")
assert search["stop"] == reference_search["stop"]
assert search["log_likelihood"] == reference_search["log_likelihood"]
assert search["tree"] == reference_search["tree"]
lines = [
    "# Joint verification cache results",
    "",
    f"All 54 neighbor fits passed; maximum full-rescoring difference: {error:g}.",
    "All saved fitted branch lengths are identical to the full-pruning reference.",
    f"The 60-tip fit retains log likelihood {initial['log_likelihood']:.12f}.",
    "The 30-tip search retains its tree, log likelihood "
    f"{search['log_likelihood']:.12f},",
    f"and `{search['stop']}` stopping reason. It remains incomplete.",
    "",
    "## Complete-fit benchmarks",
    "",
    "Medians of three fresh-process measurements after one warm-up; 500 sites.",
    "Full means the preceding adaptive full-pruning verifier, "
    "not the old fixed-step checker.",
    "Peak RSS covers the whole process. Complete fitting and "
    "independent rescoring are timed.",
    "",
    "| Tips | Gamma | Full seconds | Cached seconds | Faster | Full MiB | Cached MiB |",
    "| ---: | --- | ---: | ---: | ---: | ---: | ---: |",
]
summary = []
for n in (30, 100):
    for gamma in (0, 1):
        results = {}
        for implementation in ("full", "cached"):
            values = [
                read(BASE / f"benchmark-{n}-{gamma}-{implementation}-{i}.json")
                for i in (1, 2, 3)
            ]
            assert all("error" not in r for r in values), values
            results[implementation] = values
        full, cached = results["full"], results["cached"]
        for a, b in zip(full, cached):
            assert a["tree"] == b["tree"]
            assert abs(a["log_likelihood"] - b["log_likelihood"]) < 1e-7
        before, after = [
            median(r["seconds"] for r in group) for group in (full, cached)
        ]
        memory = [median(r["peak_mib"] for r in group) for group in (full, cached)]
        speed = 100 * (1 - after / before)
        lines.append(
            f"| {n} | {bool(gamma)} | {before:.3f} | {after:.3f} | {speed:.1f}% | "
            f"{memory[0]:.1f} | {memory[1]:.1f} |"
        )
        summary.append(
            dict(
                tips=n,
                gamma=bool(gamma),
                full_seconds=before,
                cached_seconds=after,
                percent_faster=speed,
                full_mib=memory[0],
                cached_mib=memory[1],
            )
        )
lines += [
    "",
    "All measured fits passed; both versions return identical fitted trees and",
    "independently rescored likelihoods in these paired cases. Memory grows with",
    "patterns and rate categories; these results are not a universal speed guarantee.",
]
(BASE / "RESULTS.md").write_text("\n".join(lines) + "\n")
(BASE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print("Saved numerical comparisons and benchmark summary.")
