"""Paired complete fixed-topology fits with constant and gamma rates."""

import json
import os
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood import _sequence_coordinate as coordinate
from validation.inference_cleanup.import_snapshot import load_snapshot
python_sweeps = load_snapshot('validation.compiled_sweeps.reference')
from validation.stable_search_profile.candidate_coordinate import optimize as new
from validation.inference_cleanup.import_snapshot import load_snapshot
old = load_snapshot('validation.stable_search_profile.reference_coordinate').optimize

# Preserve the original Python sweep while comparing scalar preparation.
coordinate.coordinate_candidate = python_sweeps.coordinate_candidate

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"

model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
tree = toytree.rtree.unittree(30, seed=4).unroot()
for node in tree:
    node._dist *= 0.4
tree._update()
rows = []
for mixture in (None, toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)):
    alignment = tree.pcm.simulate_sequence_alignment(
        2000, model=model, rate_mixture=mixture, seed=8, return_type="alignment"
    )
    for rep in range(-1, 3):
        pair = []
        for mode, optimize in (
            [("before", old), ("after", new)]
            if rep % 2 == 0
            else [("after", new), ("before", old)]
        ):
            python_sweeps.optimize = optimize
            start = time.perf_counter()
            result = toytree.infer.fit_sequence_tree(
                tree, alignment, model=model, rate_mixture=mixture, full=True
            )
            elapsed = time.perf_counter() - start
            pair.append(result)
            if rep >= 0:
                rows.append(
                    dict(
                        categories=1 if mixture is None else 4,
                        mode=mode,
                        rep=rep,
                        seconds=elapsed,
                        score=result["log_likelihood"],
                        solver=result["solver"],
                    )
                )
        np.testing.assert_array_equal(
            [n.dist for n in pair[0]["tree"]], [n.dist for n in pair[1]["tree"]]
        )
        assert pair[0]["solver"] == pair[1]["solver"]
        print(mixture, rep, elapsed, flush=True)
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
