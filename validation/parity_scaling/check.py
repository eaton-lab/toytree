"""Independently score both implementations and summarize matched scaling cases."""

import hashlib
import importlib.metadata
import json
import platform
import statistics
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
inputs = json.loads((base / "inputs.json").read_text())
rrows = pd.read_csv(base / "phangorn.tsv", sep="\t")
summary = []
for case in inputs:
    name = case["dataset"]
    truth = toytree.tree(case["truth"])
    aln = toytree.io.read_alignment(base / f"{name}.fasta")
    toy = json.loads((base / f"{name}-toytree.json").read_text())
    rr = rrows[rrows.dataset == name]
    assert len(toy) == len(rr) == 3
    for row in toy:
        assert row["complete"] and not row["errors"]
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=row["frequencies"],
            exchangeabilities=row["exchangeabilities"],
        )
        tree = toytree.tree(row["tree"])
        ctx = _SequencePruning(tree, aln, model, "likelihood")
        score = ctx.evaluate(np.array([n.dist for n in tree]))[0] @ ctx.counts
        np.testing.assert_allclose(score, row["score"], atol=1e-7, rtol=0)
        np.testing.assert_allclose(score, toy[0]["score"], atol=1e-7, rtol=0)
    rf = []
    for _, row in rr.iterrows():
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=row[["A", "C", "G", "T"]].to_numpy(float),
            exchangeabilities=row[["AC", "AG", "AT", "CG", "CT", "GT"]].to_numpy(float),
        )
        tree = toytree.tree(row.tree)
        ctx = _SequencePruning(tree, aln, model, "likelihood")
        score = ctx.evaluate(np.array([n.dist for n in tree]))[0] @ ctx.counts
        np.testing.assert_allclose(score, row.score, atol=1e-7, rtol=0)
        rf.append(tree.distance.get_treedist_rf(truth))
    t = statistics.median(r["seconds"] for r in toy)
    r = statistics.median(rr.seconds)
    summary.append(
        dict(
            dataset=name,
            taxa=case["taxa"],
            sites=case["sites"],
            toytree_seconds=t,
            phangorn_seconds=r,
            ratio=t / r,
            toytree_score=toy[0]["score"],
            phangorn_score=float(rr.score.iloc[0]),
            toytree_rf=toy[0]["rf_to_truth"],
            phangorn_rf=rf,
            between_rf=toytree.tree(toy[0]["tree"]).distance.get_treedist_rf(
                toytree.tree(rr.tree.iloc[0])
            ),
            start_rf=case["start_rf"],
            proposals=toy[0]["proposals"],
            full_refits=toy[0]["full_refits"],
            stop=toy[0]["stop"],
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
metadata = dict(
    python=platform.python_version(),
    platform=platform.platform(),
    threads=1,
    versions={
        n: importlib.metadata.version(n) for n in ("numpy", "scipy", "numba", "pandas")
    },
    sources={
        str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in base.glob("*.py")
    },
)
(base / "environment.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(json.dumps(summary, indent=2))
print("Independently verified six ToyTree and six phangorn endpoints.")
