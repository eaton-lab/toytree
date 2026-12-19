"""Independently verify measured endpoints and summarize runtime distributions."""

import csv
import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

BASE = Path(__file__).resolve().parent
rows = []
for case in ["woodmouse", "laurasiatherian"]:
    alignment = toytree.io.read_alignment(f"validation/empirical_search/{case}.fasta")
    reference = json.loads((BASE / "runs" / f"{case}-pruning-0.json").read_text())
    for mode in ["pruning", "combined", "reuse"]:
        results = []
        for rep in range(3):
            row = json.loads((BASE / "runs" / f"{case}-{mode}-{rep}.json").read_text())
            assert row["status"] == "returned", row
            for key in [
                "topology_id",
                "stop",
                "complete",
                "proposals",
                "full_refits",
                "neighborhood_verified",
                "joint_neighborhood_verified",
            ]:
                assert row[key] == reference[key], (case, mode, key)
            np.testing.assert_allclose(
                row["score"], reference["score"], rtol=0, atol=1e-7
            )
            tree = toytree.tree(row["tree"])
            model = toytree.infer.NucleotideModel(
                "GTR",
                base_frequencies=row["frequencies"],
                exchangeabilities=row["exchangeabilities"],
            )
            context = _SequencePruning(tree, alignment, model, "likelihood")
            sites = context.evaluate(np.array([n.dist for n in tree]))[0]
            score = float(sites @ context.counts)
            np.testing.assert_allclose(score, row["score"], rtol=0, atol=1e-7)
            results.append(row)
        record = dict(
            case=case,
            mode=mode,
            median=statistics.median(r["seconds"] for r in results),
            durations=[r["seconds"] for r in results],
            peak_mib=max(r["peak_rss_kib"] for r in results) / 1024,
        )
        rows.append(record)
print(json.dumps(rows, indent=2))
(BASE / "summary.json").write_text(json.dumps(rows, indent=2) + "\n")

# The R comparison uses estimated frequencies and its own search strategy.

external = []
with (BASE / "phangorn-estimated.tsv").open() as stream:
    for row in csv.DictReader(stream, delimiter="\t"):
        alignment = toytree.io.read_alignment(
            f"validation/empirical_search/{row['dataset']}.fasta"
        )
        tree = toytree.tree(row["tree"])
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=[float(row[k]) for k in "ACGT"],
            exchangeabilities=[
                float(row[k]) for k in ["AC", "AG", "AT", "CG", "CT", "GT"]
            ],
        )
        context = _SequencePruning(tree, alignment, model, "likelihood")
        score = context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        error = abs(score - float(row["final_score"]))
        assert error < 1e-7
        external.append(
            dict(dataset=row["dataset"], repetition=row["rep"], error=error)
        )
(BASE / "phangorn-rescored.json").write_text(json.dumps(external, indent=2) + "\n")
