"""Independently rescore endpoints and verify that both tools used the same starts."""

import json
import statistics
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
rows = json.loads((base / "results.json").read_text())
rrows = pd.read_csv(base / "phangorn-estimated.tsv", sep="\t")
starts = pd.read_csv(
    "validation/compiled_likelihood/results/reference-inputs.tsv", sep="\t"
)
summary = []
for dataset in ("woodmouse", "laurasiatherian"):
    alignment = toytree.io.read_alignment(
        f"validation/empirical_search/{dataset}.fasta"
    )
    expected = toytree.tree(starts.loc[starts.dataset == dataset, "start_tree"].iloc[0])
    for row in (r for r in rows if r["case"][0] == dataset):
        assert row["status"] == "returned", row
        actual = toytree.tree(row["start_tree"])
        assert actual.get_topology_id() == expected.get_topology_id()
        a = actual.distance.get_tip_distance_matrix(df=True)
        e = expected.distance.get_tip_distance_matrix(df=True).loc[a.index, a.columns]
        np.testing.assert_allclose(a, e, rtol=0, atol=1e-12)
    combined = [
        dict(
            tree=r["tree"],
            score=r["score"],
            pi=r["frequencies"],
            q=r["exchangeabilities"],
        )
        for r in rows
        if r["case"][0] == dataset
    ]
    combined += [
        dict(
            tree=r.tree,
            score=r.final_score,
            pi=[r.A, r.C, r.G, r.T],
            q=[r.AC, r.AG, r.AT, r.CG, r.CT, r.GT],
        )
        for r in rrows.itertuples()
        if r.dataset == dataset
    ]
    assert len({toytree.tree(row["tree"]).get_topology_id() for row in combined}) == 1
    for row in combined:
        tree = toytree.tree(row["tree"])
        model = toytree.infer.NucleotideModel(
            "GTR", base_frequencies=row["pi"], exchangeabilities=row["q"]
        )
        context = _SequencePruning(tree, alignment, model, "likelihood")
        sites = context.evaluate(np.array([n.dist for n in tree]))[0]
        np.testing.assert_allclose(
            sites @ context.counts, row["score"], rtol=0, atol=1e-7
        )
    for audit in (False, True):
        selected = [r for r in rows if r["case"][0] == dataset and r["audit"] == audit]
        assert len(selected) == 3
        summary.append(
            dict(
                dataset=dataset,
                audit=audit,
                median=statistics.median(r["seconds"] for r in selected),
                score=selected[0]["score"],
                proposals=selected[0]["proposals"],
                refits=selected[0]["full_refits"],
                stop=selected[0]["stop"],
            )
        )
    selected = rrows[rrows.dataset == dataset]
    summary.append(
        dict(
            dataset=dataset,
            tool="phangorn",
            median=float(selected.search_seconds.median()),
            score=float(selected.final_score.iloc[0]),
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
