"""Pilot direct fits on larger simulated alignments, retaining failure reports."""

import json
import os
import time
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import toytree
from validation.direct_branch.prototype import fit

rows = (
    json.loads(Path(__file__).with_suffix(".json").read_text())
    if Path(__file__).with_suffix(".json").exists()
    else []
)
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
for size in [30, 100, 300]:
    if sum(row["size"] == size for row in rows) == 6:
        continue
    truth = toytree.rtree.unittree(size, seed=4).unroot()
    for n in truth:
        n._dist *= 0.4
    truth._update()
    alignment = truth.pcm.simulate_sequence_alignment(
        2000, model=model, seed=8, return_type="alignment"
    )
    tree = truth.copy()
    for n in tree:
        n._dist *= 1.5
    tree._update()
    fit(tree, alignment, model)
    toytree.infer.fit_sequence_tree(tree, alignment, model=model)
    for rep in range(3):
        for mode in ["current", "direct"] if rep % 2 == 0 else ["direct", "current"]:
            start = time.perf_counter()
            if mode == "direct":
                output, report = fit(tree, alignment, model)
            else:
                result = toytree.infer.fit_sequence_tree(
                    tree, alignment, model=model, full=True
                )
                output, report = (
                    result["tree"],
                    dict(score=result["log_likelihood"], verified=True),
                )
            elapsed = time.perf_counter() - start
            checked = toytree.infer.sequence_tree_loglikelihood(
                output, alignment, model=model
            )
            assert abs(checked - report["score"]) < 1e-7
            row = dict(size=size, mode=mode, rep=rep, seconds=elapsed, report=report)
            rows.append(row)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
            print(row, flush=True)
