"""Summarize every held-out case without tuning or omitting failures."""

import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent
MARGIN = 1e-4
rows = [json.loads(p.read_text()) for p in sorted(BASE.glob("[0-9]*.json"))]
refs = [r for r in rows if r["config"]["strategy"] == "exhaustive"]
runs = [r for r in rows if r["config"]["strategy"] != "exhaustive"]
assert len(runs) == 72 and len(refs) == 4, "Finish the held-out matrix first"
reference = {}
for r in refs:
    if "error" in r:
        continue
    assert len(r["topologies"]) == 105
    fits = [f for t in r["topologies"] for f in t["fits"] if "score" in f]
    reference[(r["config"]["scenario"], r["config"]["seed"])] = max(
        f["score"] for f in fits
    )
for r in runs:
    if "error" not in r:
        assert r["proposals"] <= r["proposal_limit"]
        assert r["full_refits"] <= r["refit_limit"]
        if r["config"]["n"] == 6:
            r["reference_gap"] = (
                reference[(r["config"]["scenario"], r["config"]["seed"])] - r["score"]
            )
groups = defaultdict(dict)
for r in runs:
    c = r["config"]
    groups[(c["n"], c["scenario"], c["seed"], c["start"])][c["strategy"]] = r
comparisons = []
for key, g in sorted(groups.items()):
    if not all(s in g for s in ("single", "fixed", "adaptive")):
        continue
    for baseline in ("single", "fixed"):
        if "error" in g["adaptive"] or "error" in g[baseline]:
            comparisons.append(dict(case=key, baseline=baseline, outcome="failure"))
            continue
        gain = g["adaptive"]["score"] - g[baseline]["score"]
        comparisons.append(
            dict(
                case=key,
                baseline=baseline,
                gain=gain,
                outcome="win"
                if gain > MARGIN
                else ("loss" if gain < -MARGIN else "tie"),
            )
        )
lines = [
    "# Held-out adaptive allocation results",
    "",
    f"{len(runs)} searches; {len(refs)} exhaustive six-tip references.",
    "Comparison margin 0.0001 is for reporting, not fitting or acceptance.",
    "Each case has matched total proposal and full-fit allowances; actual",
    "work differs. Times are single diagnostic runs, not speed benchmarks.",
    "The fixed baseline uses one-third per-start caps; it is not the uncapped",
    "default perturbation workflow.",
    "",
    "| Policy | Successful workers | Median proposals | Median full fits | Median RF |",
    "| --- | ---: | ---: | ---: | ---: |",
]
for s in ("single", "fixed", "adaptive"):
    group = [r for r in runs if r["config"]["strategy"] == s]
    good = [r for r in group if "error" not in r]
    if good:
        lines.append(
            f"| {s} | {len(good)}/{len(group)} | "
            f"{median(r['proposals'] for r in good):g} | "
            f"{median(r['full_refits'] for r in good):g} | "
            f"{median(r['rf'] for r in good):.3f} |"
        )
lines += [
    "",
    "## Exhaustive reference coverage",
    "",
    "| Scenario / seed | Topologies with a verified fit | Failed fits / 210 |",
    "| --- | ---: | ---: |",
]
for r in refs:
    c = r["config"]
    good = [t for t in r.get("topologies", []) if any("score" in f for f in t["fits"])]
    fits = [f for t in good for f in t["fits"] if "score" in f]
    lines.append(f"| {c['scenario']} / {c['seed']} | {len(good)} | {210-len(fits)} |")
lines += ["", "## Matched score comparisons"]
for baseline in ("single", "fixed"):
    counts = Counter(r["outcome"] for r in comparisons if r["baseline"] == baseline)
    lines += ["", f"Adaptive versus {baseline}: {dict(counts)}."]
lines += [
    "",
    "| Tips/scenario/seed/start | Gain over single | Gain over fixed |",
    "| --- | ---: | ---: |",
]
for key, g in sorted(groups.items()):
    if not all("score" in g.get(s, {}) for s in ("single", "fixed", "adaptive")):
        continue
    lines.append(
        "| "
        + "/".join(map(str, key))
        + " | "
        + " | ".join(
            f"{g['adaptive']['score'] - g[s]['score']:.4f}" for s in ("single", "fixed")
        )
        + " |"
    )
lines += ["", "## Completion and reference checks", ""]
for s in ("single", "fixed", "adaptive"):
    good = [r for r in runs if r["config"]["strategy"] == s and "score" in r]
    small = [r for r in good if r["config"]["n"] == 6]
    matches = sum(abs(r["reference_gap"]) <= MARGIN for r in small)
    stops = dict(Counter(r["best_stop"] for r in good))
    lines.append(
        f"- {s}: six-tip reference matches {matches}/{len(small)}; "
        f"selected result stops {stops}."
    )
lines += [
    "",
    "Exhaustive topology coverage uses two numerical branch starts and is not",
    "a proof of a continuous global optimum. RF to the generating tree and",
    "likelihood recovery answer different questions on noisy finite alignments.",
    "All worker errors and timeouts remain in raw JSON. A successful worker can",
    "return a budget-limited search. Raw chunks retain cap/continuation decisions.",
    "",
    f"Worker errors/timeouts: {sum('error' in r for r in rows)}.",
]
lines += [
    "",
    "## Decision and limits",
    "",
    "Retain adaptive allocation as an opt-in mode, with fixed allocation unchanged",
    "by default. Among 23 fully comparable cases it improved on fixed allocation",
    "10 times, tied 11, and lost twice. It improved on a single longer run six",
    "times, tied 15, and lost twice. These are case counts, not independent",
    "statistical trials: each simulated alignment has two starting trees.",
    "",
    "The three failed workers are the same 30-tip short-internal seed-53 random",
    "start. All three policies failed the initial fit's independent optimality",
    "check, before an allocation decision. They are retained as a shared fitting",
    "failure, not scored as ties or silently replaced by another initialization.",
    "There were no recorded worker timeouts. The interrupted coordinator's unsaved",
    "work was rerun with identical inputs, as documented in README.md.",
    "",
    "Adaptive searches used a median 25 full fits versus 15 for fixed allocation.",
    "Matched allowances are not equal actual work or CPU time. This is evidence",
    "for an optional search-quality tradeoff, not a speed advantage or universal",
    "topology recovery. All successful six-tip searches matched their numerical",
    "reference; noisy larger cases retained poor or incomplete recovery in some runs.",
    "",
    "The shipped implementation reproduces held-out prototype decisions and scores",
    "in public-compatibility.json. It adds safe integer doubling and an exact-cap",
    "completion-label correction without changing the decision policy.",
]
(BASE / "RESULTS.md").write_text("\n".join(lines) + "\n")
(BASE / "summary.json").write_text(json.dumps(comparisons, indent=2) + "\n")
print("\n".join(lines[:20]))
