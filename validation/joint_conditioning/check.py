"""Independently verify scaled-coordinate search endpoints and unchanged work counts."""

import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
rows = json.loads((base / "search.json").read_text())
summary = []
for name in ("woodmouse", "laurasiatherian"):
    subset = [r for r in rows if r["case"][0] == name]
    assert len(subset) == 6
    first = subset[0]
    alignment = toytree.io.read_alignment(f"validation/empirical_search/{name}.fasta")
    for row in subset:
        assert row["status"] == "returned"
        for key in (
            "topology_id",
            "proposals",
            "full_refits",
            "stop",
            "complete",
            "neighborhood_verified",
            "joint_neighborhood_verified",
        ):
            assert row[key] == first[key], key
        np.testing.assert_allclose(row["score"], first["score"], rtol=0, atol=1e-7)
        tree = toytree.tree(row["tree"])
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=row["frequencies"],
            exchangeabilities=row["exchangeabilities"],
        )
        context = _SequencePruning(tree, alignment, model, "likelihood")
        site = context.evaluate(np.array([n.dist for n in tree]))[0]
        np.testing.assert_allclose(
            site @ context.counts, row["score"], rtol=0, atol=1e-7
        )
    summary.append(
        dict(
            dataset=name,
            **{
                mode: statistics.median(
                    r["seconds"] for r in subset if r["mode"] == mode
                )
                for mode in ("reference", "scaled")
            },
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(summary)

for row in json.loads((base / "benchmark.json").read_text()):
    alignment = toytree.io.read_alignment(
        f"validation/empirical_search/{row['dataset']}.fasta"
    )
    tree = toytree.tree(row["tree"])
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=row["frequencies"],
        exchangeabilities=row["exchangeabilities"],
    )
    context = _SequencePruning(tree, alignment, model, "likelihood")
    sites = context.evaluate(np.array([n.dist for n in tree]))[0]
    np.testing.assert_allclose(sites @ context.counts, row["score"], rtol=0, atol=1e-7)

# R uses the same recorded starts and estimates the same HKY model parameters.
rpath = base / "phangorn-estimated.tsv"
if rpath.exists():
    import pandas as pd

    rrows = pd.read_csv(rpath, sep="\t")
    starts = pd.read_csv(
        "validation/compiled_likelihood/results/reference-inputs.tsv", sep="\t"
    )
    for row in rows:
        expected = toytree.tree(
            starts.loc[starts.dataset == row["case"][0], "start_tree"].iloc[0]
        )
        actual = toytree.tree(row["start_tree"])
        assert actual.get_topology_id() == expected.get_topology_id()
        observed = actual.distance.get_tip_distance_matrix(df=True)
        reference_distances = expected.distance.get_tip_distance_matrix(df=True).loc[
            observed.index, observed.columns
        ]
        np.testing.assert_allclose(observed, reference_distances, rtol=0, atol=1e-12)

    comparisons = []
    for name in ("woodmouse", "laurasiatherian"):
        alignment = toytree.io.read_alignment(
            f"validation/empirical_search/{name}.fasta"
        )
        selected = [r for r in rows if r["case"][0] == name and r["mode"] == "scaled"]
        expected = toytree.tree(selected[0]["tree"]).get_topology_id()
        for r in rrows[rrows.dataset == name].itertuples():
            tree = toytree.tree(r.tree)
            assert tree.get_topology_id() == expected
            model = toytree.infer.NucleotideModel(
                "GTR",
                base_frequencies=[r.A, r.C, r.G, r.T],
                exchangeabilities=[r.AC, r.AG, r.AT, r.CG, r.CT, r.GT],
            )
            context = _SequencePruning(tree, alignment, model, "likelihood")
            sites = context.evaluate(np.array([n.dist for n in tree]))[0]
            np.testing.assert_allclose(
                sites @ context.counts, r.final_score, rtol=0, atol=1e-7
            )
        toytime = statistics.median(r["seconds"] for r in selected)
        rtime = float(rrows.loc[rrows.dataset == name, "search_seconds"].median())
        comparisons.append(
            dict(
                dataset=name,
                toytree_seconds=toytime,
                phangorn_seconds=rtime,
                ratio=toytime / rtime,
            )
        )
    (base / "comparison.json").write_text(json.dumps(comparisons, indent=2) + "\n")
    print(comparisons)
