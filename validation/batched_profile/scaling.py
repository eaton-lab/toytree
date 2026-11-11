"""Check joint conditioning beyond the two empirical constant-rate examples."""

import json
import os
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from validation.inference_cleanup.import_snapshot import load_snapshot
Reference = load_snapshot('validation.batched_profile.reference_edge').FixedEdgeLikelihood

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
original = FixedEdgeLikelihood.objective
reference = Reference.objective
rows = []
for size, family, categories in ((30, "HKY85", 4), (30, "GTR", 1), (100, "HKY85", 1)):
    tree = toytree.rtree.unittree(size, seed=17).unroot()
    for node in tree:
        node._dist *= 0.2
    tree._update()
    options = dict(base_frequencies=[0.3, 0.2, 0.15, 0.35])
    options.update(
        dict(kappa=3)
        if family == "HKY85"
        else dict(exchangeabilities=[1, 3, 2, 0.7, 4, 1])
    )
    model = toytree.infer.NucleotideModel(family, **options)
    mixture = (
        None
        if categories == 1
        else toytree.infer.SiteRateMixture.discrete_gamma(0.7, categories)
    )
    alignment = tree.pcm.simulate_sequence_alignment(
        1000, model=model, rate_mixture=mixture, seed=24, return_type="alignment"
    )
    for rep in range(-1, 3):
        for mode in ("reference", "compiled") if rep % 2 else ("compiled", "reference"):
            FixedEdgeLikelihood.objective = (
                reference if mode == "reference" else original
            )
            begin = time.perf_counter()
            fit = toytree.infer.fit_sequence_tree(
                tree,
                alignment,
                model=model,
                rate_mixture=mixture,
                fit_parameters=(
                    "kappa" if family == "HKY85" else "exchangeabilities",
                    "base_frequencies",
                ),
                full=True,
            )
            elapsed = time.perf_counter() - begin
            score = toytree.infer.sequence_tree_loglikelihood(
                fit["tree"], alignment, model=fit["fitted_model"], rate_mixture=mixture
            )
            np.testing.assert_allclose(score, fit["log_likelihood"], rtol=0, atol=1e-7)
            if rep >= 0:
                rows.append(
                    dict(
                        taxa=size,
                        model=family,
                        categories=categories,
                        mode=mode,
                        rep=rep,
                        seconds=elapsed,
                        score=score,
                        solver=fit["solver"],
                    )
                )
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2, default=str) + "\n"
                )
                print(size, family, categories, mode, elapsed, score, flush=True)
FixedEdgeLikelihood.objective = original
