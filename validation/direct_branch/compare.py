"""Summarize matched fits and independently rescore phangorn endpoints."""

import csv
import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).resolve().parent
rows = list(csv.DictReader((base / "phangorn.tsv").open(), delimiter="\t"))
measurements = json.loads((base / "scaling.json").read_text())
checks, summary = [], []
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
for size in [30, 100, 300]:
    row = dict(size=size)
    for mode in ["current", "direct"]:
        selected = [r for r in measurements if r["size"] == size and r["mode"] == mode]
        assert len(selected) == 3
        assert all(r["report"]["verified"] for r in selected)
        values = [r["seconds"] for r in selected]
        row[mode] = dict(
            median=statistics.median(values), range=[min(values), max(values)]
        )
    current = [
        r["report"]["score"]
        for r in measurements
        if r["size"] == size and r["mode"] == "current"
    ]
    direct = [
        r["report"]["score"]
        for r in measurements
        if r["size"] == size and r["mode"] == "direct"
    ]
    np.testing.assert_allclose(current, direct, atol=1e-7, rtol=0)
    reference = [r for r in rows if int(r["size"]) == size]
    row["phangorn"] = statistics.median(float(r["seconds"]) for r in reference)
    alignment = toytree.io.read_alignment(base / "inputs" / f"{size}.fasta")
    for result in reference:
        tree = toytree.tree(result["tree"])
        context = _SequencePruning(tree, alignment, model, "likelihood")
        score = float(
            context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        )
        error = abs(score - float(result["score"]))
        assert error < 1e-7
        checks.append(dict(size=size, rep=result["rep"], error=error, score=score))
    summary.append(row)
print(json.dumps(summary, indent=2))
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
(base / "phangorn-checks.json").write_text(json.dumps(checks, indent=2) + "\n")
