"""Save reference agreement and fresh-process timing summaries."""

import json
import statistics
import warnings
from pathlib import Path

import toytree

base = Path(__file__).parent
ref = json.loads((base / "reference.json").read_text())
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
rows = []
with warnings.catch_warnings(record=True) as caught:
    for newick, r in zip(ref["inputs"], ref["fits"]):
        fit = toytree.infer.fit_sequence_tree(
            toytree.tree(newick), ref["alignment"], model=model, full=True
        )
        rows.append(
            dict(
                log_likelihood=fit["log_likelihood"],
                reference=r["log_likelihood"],
                absolute_difference=abs(fit["log_likelihood"] - r["log_likelihood"]),
            )
        )
bench = [json.loads(x) for x in (base / "benchmark.jsonl").read_text().splitlines()]
timings = []
for n in sorted({x["taxa"] for x in bench}):
    selected = [x for x in bench if x["taxa"] == n and not x["warmup"]]
    timings.append(
        dict(
            taxa=n,
            repetitions=len(selected),
            median_seconds=statistics.median(x["search_seconds"] for x in selected),
            max_peak_rss_mib=max(x["peak_rss_kib"] for x in selected) / 1024,
            median_cached_50_seconds=statistics.median(
                x["cached_50_seconds"] for x in selected
            ),
            median_full_50_seconds=statistics.median(
                x["full_50_seconds"] for x in selected
            ),
            all_completed=all(
                x.get("stop_reason") == "no_improving_nni" for x in selected
            ),
        )
    )
summary = dict(
    reference_rows=rows,
    max_reference_difference=max(x["absolute_difference"] for x in rows),
    reference_warnings=list(dict.fromkeys(str(w.message) for w in caught)),
    timings=timings,
)
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps({k: v for k, v in summary.items() if k != "reference_rows"}, indent=2))
