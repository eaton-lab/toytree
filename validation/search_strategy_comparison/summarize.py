"""Summarize frozen outcomes, keeping failures and unfinished work visible."""

import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

BASE = Path(__file__).parent
MARGIN = 1e-4
STRATEGIES = ("single", "fixed", "adaptive")


def paired(rows, budget, other, field="score", higher_is_better=True):
    """Compare per-dataset/start medians; timing repetitions are not new datasets."""
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows:
        c = row["config"]
        if c["budget"] == budget:
            key = (c["n"], c["scenario"], c["seed"], c["start"])
            if field in row:
                groups[key][c["strategy"]].append(row[field])
            else:
                groups[key][c["strategy"]]
    counts = Counter()
    details = []
    for key, group in groups.items():
        if not group.get("adaptive") or not group.get(other):
            counts["missing_pair"] += 1
            continue
        delta = median(group["adaptive"]) - median(group[other])
        advantage = delta if higher_is_better else -delta
        outcome = (
            "win" if advantage > MARGIN else "loss" if advantage < -MARGIN else "tie"
        )
        counts[outcome] += 1
        details.append(
            dict(
                case=key,
                difference=delta,
                outcome=outcome,
                repetitions=[len(group["adaptive"]), len(group[other])],
            )
        )
    return dict(counts=dict(counts), details=details)


def main():
    """Write an auditable summary and compact Markdown report."""
    records = []
    for path in sorted(BASE.glob("*.json")):
        row = json.loads(path.read_text())
        if isinstance(row, dict) and "config" in row:
            records.append(row)
    refs = [r for r in records if r["config"]["strategy"] == "exhaustive"]
    rows = [r for r in records if r["config"]["strategy"] != "exhaustive"]
    expected = len(json.loads((BASE / "frozen.json").read_text())["configs"])
    summary = dict(
        expected=expected,
        saved=len(records),
        comparisons={},
        rf_comparisons={},
        references=[],
        aggregate=[],
    )
    lines = [
        "# Search strategy comparison results",
        "",
        f"Saved {len(records)} of {expected} planned workers. "
        "No missing worker is treated as success.",
        "",
        "Fixed means fixed **thirds** of the work budgets, not the uncapped "
        "default fixed allocator. Elapsed runs retain the same work ceilings. "
        "Three elapsed repetitions reuse each dataset and are not "
        "independent simulations.",
        "",
        "## Outcomes and resources",
        "",
        "| Budget | Taxa | Strategy | Scored / runs | Complete | Deadlines | "
        "Failures | Median seconds | Median peak RSS MiB |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|",
    ]
    for budget in ("work", "elapsed"):
        for n in (6, 30, 60, 100):
            for strategy in STRATEGIES:
                chosen = [
                    r
                    for r in rows
                    if r["config"]["budget"] == budget
                    and r["config"]["n"] == n
                    and r["config"]["strategy"] == strategy
                ]
                if not chosen:
                    continue
                measured = [r for r in chosen if "search_seconds" in r]
                item = dict(
                    budget=budget,
                    n=n,
                    strategy=strategy,
                    runs=len(chosen),
                    scored=sum("score" in r for r in chosen),
                    complete=sum(r.get("complete", False) for r in chosen),
                    deadlines=sum(r.get("status") == "deadline" for r in chosen),
                    failures=sum(
                        r.get("status") in ("failure", "worker_failure") for r in chosen
                    ),
                    numerical_failures=sum(bool(r.get("failures")) for r in chosen),
                    seconds=median(r["search_seconds"] for r in measured)
                    if measured
                    else None,
                    rss=median(r["peak_process_rss_mib"] for r in measured)
                    if measured
                    else None,
                    rf=median(r["rf"] for r in chosen if "rf" in r)
                    if any("rf" in r for r in chosen)
                    else None,
                    refit_fraction=sum(r["refit_seconds"] for r in measured)
                    / sum(r["search_seconds"] for r in measured)
                    if measured
                    else None,
                    local_fraction=sum(r["local_seconds"] for r in measured)
                    / sum(r["search_seconds"] for r in measured)
                    if measured
                    else None,
                )
                summary["aggregate"].append(item)
                seconds = f"{item['seconds']:.3f}" if measured else "unavailable"
                rss = f"{item['rss']:.1f}" if measured else "unavailable"
                lines.append(
                    f"| {budget} | {n} | {strategy} | {item['scored']}/{len(chosen)} | "
                    f"{item['complete']} | {item['deadlines']} | {item['failures']} | "
                    f"{seconds} | {rss} |"
                )
    lines += [
        "",
        "Failure counts above refer to worker/initial exceptions; numerical failures "
        "inside returned searches are retained separately in JSON. "
        "Completion means all "
        "requested local checks finished, not that a global optimum was found. RSS is "
        "the fresh process high-water mark, including imports and input preparation.",
        "",
        "## Paired likelihood comparisons",
        "",
    ]
    for budget in ("work", "elapsed"):
        for other in ("fixed", "single"):
            comp = paired(rows, budget, other)
            summary["comparisons"][budget + "-adaptive-vs-" + other] = comp
            lines.append(f"- {budget}, adaptive versus {other}: {comp['counts']}.")
    lines += [
        "",
        "Differences within 1e-4 are reported as ties. Elapsed comparisons use "
        "the median available score per dataset/start; JSON records availability, "
        "and missing fits are never assigned an invented likelihood.",
        "",
        "## Topology recovery",
        "",
        "Normalized RF measures distance from the generating topology; lower is "
        "better. Wins below mean lower RF, not higher likelihood. Repetitions "
        "are summarized within each dataset/start as above.",
        "",
    ]
    for budget in ("work", "elapsed"):
        for other in ("fixed", "single"):
            comp = paired(rows, budget, other, "rf", False)
            summary["rf_comparisons"][budget + "-adaptive-vs-" + other] = comp
            lines.append(f"- {budget}, adaptive versus {other}: {comp['counts']}.")
    lines += [
        "",
        "## Six-tip numerical references",
        "",
    ]
    for ref in refs:
        c = ref["config"]
        if "topologies" not in ref:
            lines.append(f"- {c['scenario']}: reference worker failed.")
            continue
        fits = [fit for t in ref["topologies"] for fit in t["fits"]]
        successful = [fit for fit in fits if "score" in fit]
        best = max(f["score"] for f in successful)
        item = dict(
            scenario=c["scenario"],
            seed=c["seed"],
            best_score=best,
            successful_fits=len(successful),
            fits=len(fits),
            topologies_with_fit=sum(
                any("score" in f for f in t["fits"]) for t in ref["topologies"]
            ),
        )
        summary["references"].append(item)
        lines.append(
            f"- {c['scenario']}, seed {c['seed']}: {len(successful)}/{len(fits)} fits; "
            f"{item['topologies_with_fit']}/105 topologies; best score {best:.9f}."
        )
        item["recoveries"] = {}
        for budget in ("work", "elapsed"):
            for strategy in STRATEGIES:
                cases = [
                    r
                    for r in rows
                    if r["config"]["n"] == 6
                    and r["config"]["scenario"] == c["scenario"]
                    and r["config"]["budget"] == budget
                    and r["config"]["strategy"] == strategy
                ]
                good = [r for r in cases if "score" in r]
                matched = sum(abs(r["score"] - best) <= MARGIN for r in good)
                above = sum(r["score"] > best + MARGIN for r in good)
                item["recoveries"][budget + "-" + strategy] = dict(
                    matched=matched,
                    scored=len(good),
                    runs=len(cases),
                    above_reference=above,
                )
                lines.append(
                    f"  - {budget} {strategy}: {matched}/{len(good)} "
                    "scored runs match; "
                    f"{len(cases)-len(good)} lack scores; {above} "
                    "exceed the numerical reference."
                )
    lines += [
        "",
        "All 105 topologies are enumerated, but their branch lengths are fitted "
        "numerically from two starts. Agreement with this reference is not a proof "
        "of globally optimal continuous parameters.",
        "",
        "## Failures and missing incumbents",
        "",
    ]
    for row in rows:
        if (
            row.get("status") in ("failure", "worker_failure")
            or "score" not in row
            or row.get("failures")
        ):
            lines.append(
                f"- `{row['config']}`: {row.get('status')}; "
                f"{row.get('error', row.get('failures', []))}; "
                f"incumbent={'score' in row}."
            )
    if lines[-1] == "":
        lines.append("None recorded among saved search workers.")
    (BASE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (BASE / "RESULTS.md").write_text("\n".join(lines) + "\n")
    print(
        f"Saved {len(records)}/{expected}; comparisons:", summary["comparisons"].keys()
    )


if __name__ == "__main__":
    main()
