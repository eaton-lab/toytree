"""Independently rescore all timed R endpoints with the public NumPy evaluator."""

import csv
import json
from pathlib import Path

import numpy as np

import toytree

base = Path(__file__).resolve().parent
results = []
with (base / "results/phangorn.tsv").open() as stream:
    for row in csv.DictReader(stream, delimiter="\t"):
        alignment = toytree.io.read_alignment(
            base.parent / "empirical_search" / f'{row["dataset"]}.fasta'
        )
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=[float(row[x]) for x in "ACGT"],
            exchangeabilities=[
                float(row[x]) for x in ("AC", "AG", "AT", "CG", "CT", "GT")
            ],
        )
        score = toytree.infer.sequence_tree_loglikelihood(
            toytree.tree(row["tree"]), alignment, model=model
        )
        expected = float(row["final_score"])
        np.testing.assert_allclose(score, expected, rtol=0, atol=1e-7)
        results.append(
            dict(
                dataset=row["dataset"],
                repetition=int(row["rep"]),
                score=score,
                reference=expected,
                absolute_difference=abs(score - expected),
            )
        )
(base / "results/phangorn-rescored.json").write_text(json.dumps(results, indent=2))
