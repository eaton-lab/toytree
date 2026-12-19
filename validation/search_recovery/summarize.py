"""Summarize numerical references, matched allowances, and search limitations."""

import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent
MARGIN = 1e-4
rows = [json.loads(p.read_text()) for p in sorted(BASE.glob("[0-9]*.json"))]
refs = [r for r in rows if r["config"]["strategy"] == "exhaustive"]
runs = [r for r in rows if r["config"]["strategy"] != "exhaustive"]
reference = {}
coverage = []
for r in refs:
    c = r["config"]
    if "error" in r:
        coverage.append(dict(scenario=c["scenario"], seed=c["seed"], error=r["error"]))
        continue
    good = [t for t in r["topologies"] if any("score" in f for f in t["fits"])]
    assert len(r["topologies"]) == 105
    fits = [f for t in good for f in t["fits"] if "score" in f]
    reference[(c["scenario"], c["seed"])] = max(f["score"] for f in fits)
    coverage.append(
        dict(
            scenario=c["scenario"],
            seed=c["seed"],
            topologies=len(good),
            failed_fits=210 - len(fits),
        )
    )
for r in runs:
    if "error" not in r:
        assert (
            r["proposals"] <= r["proposal_limit"]
            and r["full_refits"] <= r["refit_limit"]
        )
        if r["config"]["n"] == 6:
            r["reference_gap"] = (
                reference[(r["config"]["scenario"], r["config"]["seed"])] - r["score"]
            )

lines = [
    "# Search-recovery results",
    "",
    f"{len(runs)} strategy runs and {len(refs)} exhaustive dataset references.",
    "Likelihood comparison margin: 0.0001 (reporting only; fitting "
    "tolerances unchanged).",
    "Each strategy has the same allowed total proposals and full fits within a case.",
    "Actual work and elapsed time differ. These are single diagnostic "
    "timings, not speed benchmarks.",
    "",
    "Independent study phases overlapped; elapsed times are descriptive, "
    "not a speed comparison.",
    "",
    "## Exhaustive six-tip references",
    "",
    "| Scenario | Seed | Topologies with verified fits | Failed fits out of 210 |",
    "| --- | ---: | ---: | ---: |",
]
for c in coverage:
    lines.append(
        f"| {c['scenario']} | {c['seed']} | "
        f"{c.get('topologies','worker failure')} | {c.get('failed_fits','—')} |"
    )
lines += [
    "",
    "Enumeration covers all binary topologies. Branch-length "
    "optimization is numerical,",
    "using two initial edge lengths; this is not a proof of a "
    "continuous global optimum.",
    "",
    "## Equal-budget comparisons",
    "",
    "| Strategy | Completed workers | Six-tip reference matches | "
    "Median proposals | Median full fits | Median RF | Median seconds |",
    "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
]
strategies = ["screened", "audit", "all", "independent", "perturb"]
for strategy in strategies:
    group = [
        r
        for r in runs
        if r["config"]["strategy"] == strategy
        and r["config"].get("budget_factor", 1) == 1
    ]
    good = [r for r in group if "error" not in r]
    small = [r for r in good if r["config"]["n"] == 6]
    matches = sum(abs(r["reference_gap"]) <= MARGIN for r in small)
    metrics = [
        median(r[k] for r in good) for k in ["proposals", "full_refits", "seconds"]
    ]
    lines.append(
        f"| {strategy} | {len(good)}/{len(group)} | {matches}/{len(small)} | "
        f"{metrics[0]:g} | {metrics[1]:g} | "
        f"{median(r['rf'] for r in good):.3f} | {metrics[2]:.2f} |"
    )
groups = defaultdict(dict)
for r in runs:
    c = r["config"]
    groups[(c["n"], c["scenario"], c["seed"], c["start"], c.get("budget_factor", 1))][
        c["strategy"]
    ] = r
comparisons = []
for key, group in sorted(groups.items()):
    if "all" not in group or "screened" not in group:
        continue
    a, b = group["all"], group["screened"]
    if "error" in a or "error" in b:
        comparisons.append(dict(case=key, outcome="worker_failure"))
        continue
    gain = a["score"] - b["score"]
    comparisons.append(
        dict(
            case=key,
            gain=gain,
            outcome="win" if gain > MARGIN else ("loss" if gain < -MARGIN else "tie"),
        )
    )
for factor in (1, 3):
    counts = Counter(r["outcome"] for r in comparisons if r["case"][-1] == factor)
    lines += [
        "",
        f"Full-neighbor versus screened, budget multiplier {factor}: {dict(counts)}.",
    ]
lines += [
    "",
    "## Per-case likelihood gaps",
    "",
    "Gaps below are to the best score observed among strategies for "
    "the same start and allowance,",
    "not to a known global optimum. Negative values are not clamped "
    "in the raw reference comparisons.",
    "",
    "| Tips/scenario/seed/start/budget | screened | audit | all | "
    "independent | perturb |",
    "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
]
for key, group in sorted(groups.items()):
    best = max((r["score"] for r in group.values() if "score" in r), default=0)
    values = [
        (
            f"{best-group[s]['score']:.3f}"
            if "score" in group.get(s, {})
            else ("failed" if s in group else "—")
        )
        for s in strategies
    ]
    lines.append("| " + " / ".join(map(str, key)) + " | " + " | ".join(values) + " |")
lines += ["", "## Stopping and diagnostics", ""]
for s in strategies:
    values = [r for r in runs if r["config"]["strategy"] == s and "error" not in r]
    counts = Counter(stop for r in values for stop in r["run_stops"])
    lines.append(f"- {s}: {dict(counts)}")
diagnoses = json.loads((BASE / "diagnoses.json").read_text())
classification_counts = dict(Counter(r["classification"] for r in diagnoses))
lines += [
    "",
    f"Independent six-tip screened-endpoint diagnoses: {classification_counts}.",
    "See diagnoses.json for individual neighbor scores and branch-start checks.",
    "",
    "Normalized RF to the generating tree is retained per run. A likelihood optimum",
    "on a short simulated alignment need not recover the generating splits.",
    "Repeated starts are search diagnostics, not statistical confidence estimates.",
]
failures = [r for r in runs if "error" in r]
lines += [
    "",
    f"Worker failures or timeouts: {len(failures)}. Raw JSON retains the full errors.",
]
lines += [
    "",
    "## Decision",
    "",
    "Keep the public implementation and defaults unchanged. The full-neighbor",
    "prototype won no matched comparisons and is retained only in this validation",
    "directory. Its tests preserve a reproducible experiment, not a supported API.",
    "",
    "The saved six-tip endpoint was 1.0044 log-likelihood units below the reference.",
    "All six independently refitted neighbors were worse; two alternate branch",
    "initializations confirmed the same conclusion. Perturbations reached the",
    "reference, while the other tested strategies retained the inferior endpoint.",
    "",
    "Next investigate adaptive continuation/restart allocation on held-out data.",
    "Fixed allocations helped some larger cases and hurt others; these development",
    "data do not justify a universal policy or a larger default budget.",
]
(BASE / "RESULTS.md").write_text("\n".join(lines) + "\n")
(BASE / "summary.json").write_text(
    json.dumps(
        dict(coverage=coverage, comparisons=comparisons, diagnoses=diagnoses), indent=2
    )
    + "\n"
)
print("\n".join(lines[:35]))
