"""Independently rescore public fixed-fit endpoints and summarize timings."""

import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

BASE = Path(__file__).resolve().parent
rows = json.loads((BASE / "large-fixed.json").read_text())
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
summary = []
for size in (30, 100, 300):
    selected = [r for r in rows if r["size"] == size]
    alignment = toytree.io.read_alignment(
        f"validation/direct_branch/inputs/{size}.fasta"
    )
    scores = []
    errors = []
    for row in selected:
        tree = toytree.tree(row["tree"])
        context = _SequencePruning(tree, alignment, model, "likelihood")
        score = float(
            context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        )
        errors.append(abs(score - row["score"]))
        assert errors[-1] < 1e-7
        assert row["solver"]["success"]
        scores.append(score)
    assert max(scores) - min(scores) < 1e-7
    result = dict(
        size=size, score_range=max(scores) - min(scores), max_rescore_error=max(errors)
    )
    for mode in ("before", "after"):
        times = [r["seconds"] for r in selected if r["mode"] == mode]
        assert len(times) == 3
        result[mode] = dict(
            median=statistics.median(times), range=[min(times), max(times)]
        )
    summary.append(result)
(BASE / "fixed-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
