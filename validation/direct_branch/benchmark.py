"""Direct coordinate optimization versus the independently checked public fit."""

import json
import os
import time
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_NNI_BACKEND"] = "numba"
import toytree
from validation.direct_branch.prototype import fit

rows = []
model = toytree.infer.NucleotideModel("HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3])
for case in ["woodmouse", "laurasiatherian"]:
    alignment = toytree.io.read_alignment(f"validation/empirical_search/{case}.fasta")
    tree = toytree.infer.infer_distance_tree(alignment)
    if any(
        len(n.children) > (3 if n.is_root() else 2) for n in tree if not n.is_leaf()
    ):
        tree = tree.mod.resolve_polytomies(dist=0, seed=0)
    tree = tree.mod.move_nni_n(n=3, mode="walk", seed=73)
    fit(tree, alignment, model)
    toytree.infer.fit_sequence_tree(tree, alignment, model=model)
    for rep in range(3):
        for mode in ["current", "direct"] if rep % 2 == 0 else ["direct", "current"]:
            start = time.perf_counter()
            if mode == "current":
                result = toytree.infer.fit_sequence_tree(
                    tree, alignment, model=model, full=True
                )
                output, report = (
                    result["tree"],
                    dict(score=result["log_likelihood"], verified=True),
                )
            else:
                output, report = fit(tree, alignment, model)
            elapsed = time.perf_counter() - start
            checked = toytree.infer.sequence_tree_loglikelihood(
                output, alignment, model=model
            )
            assert abs(checked - report["score"]) < 1e-7
            row = dict(
                case=case,
                mode=mode,
                rep=rep,
                seconds=elapsed,
                report=report,
                tree=output.write(dist_formatter="%.17g"),
            )
            rows.append(row)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
            print(case, mode, round(elapsed, 3), report, flush=True)
