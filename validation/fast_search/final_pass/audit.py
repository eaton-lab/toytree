"""Audit the frozen matched panel without substituting historical thresholds.

Run only after timing workers finish; independent rescoring is intentionally
outside the measured intervals. Incomplete or slower cases are reported as such.
This primary panel alone does not certify the complete inference goal.
"""

# Imports of ToyTree must follow selection of the frozen source directory.
# ruff: noqa: E402

import csv
import hashlib
import json
import math
import os
import statistics
import sys
from pathlib import Path

base = Path(__file__).resolve().parent
provenance = json.loads((base / "runtime-provenance.json").read_text())
runtime = Path(provenance["runtime"])
out = base / "primary"
metadata = json.loads((out / "implementation.json").read_text())
for group in (metadata["files"], provenance["input_files"]):
    for name, expected in group.items():
        actual = hashlib.sha256((runtime / name).read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"Frozen benchmark file changed: {name}")
manifest = runtime / metadata["manifest"]
assert hashlib.sha256(manifest.read_bytes()).hexdigest() == metadata["manifest_sha256"]
assert metadata["modes"] == ["fast", "phangorn"]
assert metadata["repetitions"] == 5 and metadata["warmups"] == 1
os.chdir(runtime)
sys.path.insert(0, str(runtime))

import numpy as np

import toytree
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration

assert Path(toytree.__file__).resolve().is_relative_to(runtime)
rows, summaries = [], []
for case in json.loads(manifest.read_text()):
    dataset = case["dataset"]
    alignment = toytree.io.read_alignment(case["fasta"])
    truth = toytree.tree(case["truth"])
    records = {mode: [] for mode in metadata["modes"]}
    for rep in range(5):
        pair = {}
        for mode in metadata["modes"]:
            prefix = out / f"{dataset}-{mode}-{rep}"
            failure = prefix.with_suffix(".failure.json")
            target = prefix.with_suffix(".json" if mode == "fast" else ".tsv")
            row = dict(dataset=dataset, mode=mode, rep=rep, valid=False)
            rows.append(row)
            if failure.exists():
                row["failure"] = json.loads(failure.read_text())
                continue
            if not target.exists():
                row["missing"] = True
                continue
            if mode == "fast":
                record = json.loads(target.read_text())
                if not record.get("complete") or record.get("errors"):
                    row["failure"] = record
                    continue
                frequencies = record["frequencies"]
                exchangeabilities = record["exchangeabilities"]
                alpha = record["alpha"]
            else:
                with target.open() as handle:
                    record = next(csv.DictReader(handle, delimiter="\t"))
                frequencies = [float(record[key]) for key in "ACGT"]
                exchangeabilities = [
                    float(record[key]) for key in ("AC", "AG", "AT", "CG", "CT", "GT")
                ]
                alpha = None if record["alpha"] == "NA" else float(record["alpha"])
            model = toytree.infer.NucleotideModel(
                "GTR",
                base_frequencies=frequencies,
                exchangeabilities=exchangeabilities,
            )
            mixture = (
                toytree.infer.SiteRateMixture.discrete_gamma(alpha)
                if alpha is not None
                else None
            )
            tree = toytree.tree(record["tree"])
            assert tree.ntips == alignment.nseqs
            assert set(tree.get_tip_labels()) == set(alignment.names)
            assert all(np.isfinite(n.dist) and n.dist >= 0 for n in tree[:-1])
            with search_configuration(SearchConfig()):
                independent = toytree.infer.sequence_tree_loglikelihood(
                    tree,
                    alignment,
                    model=model,
                    rate_mixture=mixture,
                )
            assert np.isfinite(independent) and np.isfinite(float(record["score"]))
            assert (
                np.isfinite(float(record["seconds"])) and float(record["seconds"]) > 0
            )
            np.testing.assert_allclose(
                independent, float(record["score"]), atol=1e-6, rtol=1e-10
            )
            row.update(
                valid=True,
                seconds=float(record["seconds"]),
                reported_score=float(record["score"]),
                independent_score=independent,
                rf_to_truth=tree.distance.get_treedist_rf(truth),
            )
            records[mode].append(row)
            pair[mode] = tree
        if len(pair) == 2:
            rows[-2]["rf_to_phangorn"] = pair["fast"].distance.get_treedist_rf(
                pair["phangorn"]
            )
    summary = dict(dataset=dataset, complete=all(len(r) == 5 for r in records.values()))
    if summary["complete"]:
        times = {
            mode: statistics.median(r["seconds"] for r in values)
            for mode, values in records.items()
        }
        summary.update(
            median_seconds=times,
            ratio=times["fast"] / times["phangorn"],
            minimum_likelihood_difference=min(
                a["independent_score"] - b["independent_score"]
                for a in records["fast"]
                for b in records["phangorn"]
            ),
            score_not_lower=all(
                a["independent_score"]
                >= b["independent_score"] - (1e-6 + 1e-10 * abs(b["independent_score"]))
                for a in records["fast"]
                for b in records["phangorn"]
            ),
            rf_not_worse=all(
                a["rf_to_truth"] <= b["rf_to_truth"]
                for a in records["fast"]
                for b in records["phangorn"]
            ),
        )
    summaries.append(summary)
complete = all(r["complete"] for r in summaries)
ratios = [r["ratio"] for r in summaries if r["complete"]]
report = dict(
    source_and_inputs_verified=True,
    frozen_import=str(Path(toytree.__file__).resolve()),
    complete=complete,
    valid_outputs=sum(r["valid"] for r in rows),
    rows=rows,
    cases=summaries,
    geomean_ratio=math.exp(statistics.mean(math.log(r) for r in ratios))
    if complete
    else None,
    maximum_ratio=max(ratios) if complete else None,
    all_primary_medians_not_slower=complete and all(r <= 1.0 for r in ratios),
    primary_quality_not_worse=complete
    and all(r["score_not_lower"] and r["rf_not_worse"] for r in summaries),
    full_goal_achieved=False,
    pending=(
        "Empirical, long-alignment, and difficult-recovery controls remain "
        "separate; do not infer universal parity."
    ),
)
(out / "audit.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))
