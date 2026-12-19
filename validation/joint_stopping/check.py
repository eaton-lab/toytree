"""Verify stopping experiments without assuming equal fitted endpoints."""

import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
summaries = []
checked = 0
for filename, key in [
    ("benchmark.json", "factor"),
    ("function_benchmark.json", "ftol"),
    ("callback.json", "mode"),
]:
    rows = json.loads((base / filename).read_text())
    for name in ("woodmouse", "laurasiatherian"):
        aln = toytree.io.read_alignment(f"validation/empirical_search/{name}.fasta")
        subset = [r for r in rows if r["case"][0] == name]
        for row in subset:
            assert row["status"] == "returned" and not row["errors"]
            model = toytree.infer.NucleotideModel(
                "GTR",
                base_frequencies=row["frequencies"],
                exchangeabilities=row["exchangeabilities"],
            )
            tree = toytree.tree(row["tree"])
            ctx = _SequencePruning(tree, aln, model, "likelihood")
            score = ctx.evaluate(np.array([n.dist for n in tree]))[0] @ ctx.counts
            np.testing.assert_allclose(score, row["score"], rtol=0, atol=1e-7)
            checked += 1
        for value in sorted({r[key] for r in subset}):
            mode = [r for r in subset if r[key] == value]
            summaries.append(
                dict(
                    experiment=filename,
                    dataset=name,
                    setting=value,
                    median=statistics.median(r["api_seconds"] for r in mode),
                    score=mode[0]["score"],
                    warnings=mode[0]["warnings"],
                )
            )
(base / "summary.json").write_text(json.dumps(summaries, indent=2) + "\n")
print(f"Independently rescored {checked} endpoints.")
