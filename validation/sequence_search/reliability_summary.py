"""Summarize the saved harder-start experiments without rerunning fits."""

import json
from collections import Counter
from pathlib import Path

base = Path(__file__).parent
cases = [json.loads(s) for s in (base / "reliability.jsonl").read_text().splitlines()]
starts = [r for c in cases for r in c.get("starts", [])]
audit = json.loads((base / "screening_audit.json").read_text())
neighbors = [r for c in audit for r in c.get("neighbors", [])]
terminal = json.loads((base / "terminal_audit.json").read_text())
summary = dict(
    cases=len(cases),
    starts=len(starts),
    stop_reasons=dict(Counter(r["stop_reason"] for r in starts)),
    recovered_starts=sum(r.get("recovered", False) for r in starts),
    recovered_selected=sum(
        c["starts"][c["best_start"]].get("recovered", False)
        for c in cases
        if "starts" in c
    ),
    initial_fit_failures=sum(r["stop_reason"] == "initial_fit_failed" for r in starts),
    complete_cases=sum(c.get("complete", False) for c in cases),
    max_process_peak_mib=max(c.get("peak_rss_kib", 0) for c in cases) / 1024,
    max_case_seconds=max(c.get("seconds", 0) for c in cases),
    max_start_seconds=max(r["seconds"] for r in starts),
    exhaustive_topology_counts=[len(c["exhaustive"]) for c in cases if c["taxa"] == 6],
    max_absolute_exhaustive_gap=max(
        abs(c["exhaustive_gap"]) for c in cases if c.get("exhaustive_gap") is not None
    ),
    exhaustive_failures=sum(
        "error" in r for c in cases for r in c.get("exhaustive", [])
    ),
    screening_starts=len(audit),
    screening_neighbors=len(neighbors),
    screening_failures=sum("error" in r for r in neighbors),
    screening_misses=[r for r in neighbors if r.get("missed_improvement")],
    terminal_neighbors=sum(len(c["neighbors"]) for c in terminal["audits"]),
    terminal_misses=sum(
        r.get("missed_improvement", False)
        for c in terminal["audits"]
        for r in c["neighbors"]
    ),
    terminal_errors=sum(
        "error" in r for c in terminal["audits"] for r in c["neighbors"]
    ),
    original_terminal_scores=[
        {k: r[k] for k in ("start", "stop_reason", "log_likelihood")}
        for r in terminal["original_starts"]
    ],
    extended_terminal_scores=[
        {k: r[k] for k in ("start", "stop_reason", "log_likelihood")}
        for r in terminal["extended_starts"]
    ],
    completed_suboptimal=[
        dict(
            taxa=c["taxa"],
            shape=c["shape"],
            scenario=c["scenario"],
            seed=c["seed"],
            source=r["source"],
            gap=r["log_likelihood_gap"],
        )
        for c in cases
        for r in c.get("starts", [])
        if r["search_complete"] and r["log_likelihood_gap"] > 1e-3
    ],
)
(base / "reliability_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
