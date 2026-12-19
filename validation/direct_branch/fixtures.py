"""Recreate matched simulation inputs and independently rescore direct endpoints."""

import json
import os
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import numpy as np

import toytree
from validation.direct_branch.prototype import fit
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).resolve().parent
(base / "inputs").mkdir(exist_ok=True)
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
rows = []
for size in [30, 100, 300]:
    tree = toytree.rtree.unittree(size, seed=4).unroot()
    for node in tree:
        node._dist *= 0.4
    tree._update()
    alignment = tree.pcm.simulate_sequence_alignment(
        2000, model=model, seed=8, return_type="alignment"
    )
    for node in tree:
        node._dist *= 1.5
    tree._update()
    original = tree.write(dist_formatter="%.17g")
    (base / "inputs" / f"{size}.nwk").write_text(original + "\n")
    alignment.write(base / "inputs" / f"{size}.fasta", format="fasta")
    result, report = fit(tree, alignment, model)
    assert tree.write(dist_formatter="%.17g") == original
    assert result.get_topology_id() == tree.get_topology_id()
    assert report["verified"] and report["converged"]
    context = _SequencePruning(result, alignment, model, "likelihood")
    score = float(
        context.evaluate(np.array([n.dist for n in result]))[0] @ context.counts
    )
    assert abs(score - report["score"]) < 1e-7
    rows.append(
        dict(
            size=size,
            error=score - report["score"],
            score=score,
            tree=result.write(dist_formatter="%.17g"),
        )
    )
(base / "independent.json").write_text(json.dumps(rows, indent=2) + "\n")
