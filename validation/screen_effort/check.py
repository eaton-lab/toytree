"""Rescore exploratory screening endpoints independently and retain medians."""

import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

for directory in ("screen_warm_start", "screen_effort"):
    base = Path("validation") / directory
    rows = json.loads((base / "production.json").read_text())
    summary = []
    for name in ("woodmouse", "laurasiatherian"):
        aln = toytree.io.read_alignment(f"validation/empirical_search/{name}.fasta")
        subset = [r for r in rows if r["case"][0] == name]
        reference = next(r for r in subset if r["mode"] == "reference")
        for row in subset:
            assert row["status"] == "returned" and not row["errors"]
            for key in ("topology_id", "proposals", "full_refits", "stop", "complete"):
                assert row[key] == reference[key]
            model = toytree.infer.NucleotideModel(
                "GTR",
                base_frequencies=row["frequencies"],
                exchangeabilities=row["exchangeabilities"],
            )
            tree = toytree.tree(row["tree"])
            context = _SequencePruning(tree, aln, model, "likelihood")
            score = (
                context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
            )
            np.testing.assert_allclose(score, row["score"], atol=1e-7, rtol=0)
            np.testing.assert_allclose(score, reference["score"], atol=1e-7, rtol=0)
        summary.append(
            dict(
                dataset=name,
                **{
                    mode: statistics.median(
                        r["api_seconds"] for r in subset if r["mode"] == mode
                    )
                    for mode in sorted({r["mode"] for r in subset})
                },
            )
        )
    (base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(directory, len(rows), "independently checked endpoints")
