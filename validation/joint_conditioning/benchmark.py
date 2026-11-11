"""Measure fully verified fits with mathematical diagonal reparameterization."""

import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.infer.src.likelihood import sequence_tree
from validation.joint_conditioning.candidate import joint_fit
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.joint_conditioning.reference_parameters').joint_fit

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
original = sequence_tree.joint_fit
starts = pd.read_csv(
    "validation/compiled_likelihood/results/reference-inputs.tsv", sep="\t"
)
rows = []
for name in ("woodmouse", "laurasiatherian"):
    tree = toytree.tree(starts.loc[starts.dataset == name, "start_tree"].iloc[0])
    alignment = toytree.io.read_alignment(f"validation/empirical_search/{name}.fasta")
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    for rep in range(-1, 3):
        for mode in ("reference", "scaled") if rep % 2 else ("scaled", "reference"):
            sequence_tree.joint_fit = reference if mode == "reference" else joint_fit
            begin = time.perf_counter()
            fit = toytree.infer.fit_sequence_tree(
                tree,
                alignment,
                model=model,
                fit_parameters=("kappa", "base_frequencies"),
                full=True,
            )
            elapsed = time.perf_counter() - begin
            score = toytree.infer.sequence_tree_loglikelihood(
                fit["tree"], alignment, model=fit["fitted_model"]
            )
            np.testing.assert_allclose(score, fit["log_likelihood"], rtol=0, atol=1e-7)
            if rep >= 0:
                row = dict(
                    dataset=name,
                    mode=mode,
                    rep=rep,
                    seconds=elapsed,
                    score=score,
                    solver=fit["solver"],
                    tree=fit["tree"].write(dist_formatter="%.17g"),
                    frequencies=fit["fitted_model"].base_frequencies.tolist(),
                    exchangeabilities=fit["fitted_model"].exchangeabilities.tolist(),
                )
                rows.append(row)
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2, default=str) + "\n"
                )
                print(name, mode, elapsed, score, flush=True)
sequence_tree.joint_fit = original
