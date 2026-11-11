"""Verify paired search work and independently rescore every endpoint."""

import json
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
rows = json.loads((base / "search.json").read_text())
assert len(rows) == 6
alignment = toytree.io.read_alignment(
    "validation/empirical_search/laurasiatherian.fasta"
)
for row in rows:
    assert row["status"] == "returned"
    for key in (
        "topology_id",
        "stop",
        "complete",
        "proposals",
        "full_refits",
        "neighborhood_verified",
        "joint_neighborhood_verified",
    ):
        assert row[key] == rows[0][key], key
    np.testing.assert_allclose(row["score"], rows[0]["score"], rtol=0, atol=1e-7)
    tree = toytree.tree(row["tree"])
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=row["frequencies"],
        exchangeabilities=row["exchangeabilities"],
    )
    context = _SequencePruning(tree, alignment, model, "likelihood")
    sites = context.evaluate(np.array([n.dist for n in tree]))[0]
    np.testing.assert_allclose(sites @ context.counts, row["score"], rtol=0, atol=1e-7)
summary = {
    mode: statistics.median(r["seconds"] for r in rows if r["mode"] == mode)
    for mode in ("reference", "candidate")
}
(base / "search-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(summary)
