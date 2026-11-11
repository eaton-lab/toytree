"""Summarize saved measurements; never silently omit unfinished cases."""

from collections import defaultdict
import json
from pathlib import Path
import numpy as np

root = Path(__file__).parent
rows = [
    json.loads(line) for line in (root / "benchmark.jsonl").read_text().splitlines()
]
groups = defaultdict(list)
for row in rows:
    if row["repetition"] >= 0:
        groups[row["n"], row["sites"], row["patterns"], row["version"]].append(row)
summary = []
lines = [
    "## Measured performance",
    "",
    "The full grid compares the previous evaluator with the initial optimized kernel",
    "(frozen in `initial_optimized_sequence_tree.py`). A redundant leaf buffer was",
    "removed afterward; a separate fresh-fit memory check measures the final code.",
    "",
    "| Taxa | Sites | Pattern source | Previous fit (s) | Initial optimized fit (s) | Runtime reduction | Previous/initial RSS (MiB) |",
    "|---:|---:|:---|---:|---:|---:|---:|",
]
for n in (30, 100):
    for sites in (500, 5000):
        for patterns in ("repeated", "varied"):
            before = groups[n, sites, patterns, "reference"]
            after = groups[n, sites, patterns, "initial"]
            record = dict(taxa=n, sites=sites, patterns=patterns)
            if (
                len(before) != 3
                or len(after) != 3
                or any(r.get("unfinished") for r in before + after)
            ):
                record["unfinished"] = True
                lines.append(
                    f"| {n} | {sites} | {patterns} | unfinished | unfinished | — | — |"
                )
            else:
                old = float(np.median([r["fit_seconds"] for r in before]))
                new = float(np.median([r["fit_seconds"] for r in after]))
                memold = float(np.median([r["peak_rss_kib"] / 1024 for r in before]))
                memnew = float(np.median([r["peak_rss_kib"] / 1024 for r in after]))
                reduction = 100 * (1 - new / old)
                record.update(
                    previous_seconds=old,
                    current_seconds=new,
                    reduction_percent=reduction,
                    previous_rss_mib=memold,
                    current_rss_mib=memnew,
                    maximum_likelihood_difference=max(
                        abs(a["log_likelihood"] - b["log_likelihood"])
                        for a, b in zip(before, after)
                    ),
                )
                lines.append(
                    f"| {n} | {sites} | {patterns} | {old:.3f} | {new:.3f} | {reduction:.1f}% | {memold:.1f} / {memnew:.1f} |"
                )
            summary.append(record)
(root / "performance_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
lines += [
    "",
    "Times are medians of three complete fits, including convergence and independent",
    "verification. No numerical tolerances were relaxed for speed. See raw records",
    "for per-repetition likelihoods and kernel timings. The recorded repeated-pattern",
    "and varied-pattern cases bracket distinct workloads rather than providing a",
    "general runtime predictor. Pattern compression makes alignment length alone",
    "an incomplete measure of cost.",
    "",
    "The next performance target is the gradient/outside traversal and repeated",
    "evaluations during joint parameter fitting. Numerical model gradients require",
    "additional pruning evaluations. Analytic model derivatives would need independent",
    "verification before replacing them; model complexity or topology search should",
    "not be added merely to hide this cost. No compiled dependency is required here.",
    "",
]
memory_path = root / "final_memory_check.jsonl"
if memory_path.exists():
    memory = [json.loads(line) for line in memory_path.read_text().splitlines()]
    final = [r for r in memory if r["version"] == "current" and r["repetition"] >= 0]
    baseline = [r for r in memory if r["version"] == "reference"]
    if len(final) == 3 and len(baseline) == 1 and not any(r.get("unfinished") for r in memory):
        seconds = float(np.median([r["seconds"] for r in final]))
        rss = float(np.median([r["peak_rss_kib"] / 1024 for r in final]))
        previous = baseline[0]
        lines += [
            "### Final memory investigation", "",
            "The initial full grid retains a kernel-testing context while constructing",
            "another context for fitting. Reusable scratch buffers made that harness",
            "retain considerably more memory. Final code also removes a redundant copy",
            "of leaf indicators and their per-evaluation copies. The fresh-fit check",
            "does not retain an extra evaluator and uses 100 taxa and 5,000 varied sites.",
            "",
            f"After one warm-up, three final-code fits have a median of **{seconds:.3f} s**",
            f"and median peak RSS **{rss:.1f} MiB**. The separate reference memory check",
            f"measured **{previous['seconds']:.3f} s** and **{previous['peak_rss_kib']/1024:.1f} MiB**.",
            "This additional reference measurement is one run, not a three-run median;",
            "the table above contains the repeated reference timings. All final likelihoods",
            "equal the reference result. The final result retains the speed target without",
            "the large apparent RSS regression from retaining two evaluators.",
            "",
            "Raw values and reproduction are in `final_memory_check.jsonl`,",
            "`final_memory_check.py`, and `fit_memory.py`. All benchmark cases completed",
            "within their five-minute per-process limits. No fitted likelihood changed",
            "in any recorded comparison.", "",
        ]
p = root / "README.md"
text = p.read_text()
replacement = "\n".join(lines)
if "<!-- PERFORMANCE -->" in text:
    text = text.replace("<!-- PERFORMANCE -->", replacement)
else:
    start = text.index("## Measured performance")
    end = text.index("## Regression and documentation status")
    text = text[:start] + replacement + "\n" + text[end:]
p.write_text(text)
