"""Compare verified fits with and without incremental coordinate warm starts."""

import json
import os
import time
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_NNI_BACKEND"] = "numba"
import toytree
from validation.incremental_branch.prototype import warm_start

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
    # Warm all kernels before measuring either path.
    warm_start(tree, alignment, model)
    toytree.infer.fit_sequence_tree(tree, alignment, model=model)
    for rep in range(3):
        for sweeps in [0, 1, 2] if rep % 2 == 0 else [2, 1, 0]:
            start = time.perf_counter()
            initial, work = (
                warm_start(tree, alignment, model, sweeps=sweeps)
                if sweeps
                else (tree, {})
            )
            warm_time = time.perf_counter() - start
            fit = toytree.infer.fit_sequence_tree(
                initial, alignment, model=model, full=True
            )
            elapsed = time.perf_counter() - start
            checked = toytree.infer.sequence_tree_loglikelihood(
                fit["tree"], alignment, model=model
            )
            assert abs(checked - fit["log_likelihood"]) < 1e-7
            rows.append(
                dict(
                    case=case,
                    rep=rep,
                    sweeps=sweeps,
                    seconds=elapsed,
                    warm_seconds=warm_time,
                    score=checked,
                    work=work,
                )
            )
            print(case, rep, sweeps, round(elapsed, 3), checked, flush=True)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
