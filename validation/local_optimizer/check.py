"""Independently verify callback search endpoints and unchanged work counts."""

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
                for mode in ("reference", "compiled")
            },
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(summary)
