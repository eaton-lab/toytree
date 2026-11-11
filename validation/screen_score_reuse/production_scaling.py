"""Bounded repeated fixed-model searches on simulated 30- and 100-tip trees."""

import json
import os
import time
import warnings
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search import _sequence_quartet as quartet
from toytree.infer.src.search._sequence_quartet import screen_candidate as production
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.screen_score_reuse.reference_screen').screen_candidate


def rescore(tree, alignment, model, rate_mixture):
    """Independently score the returned tree outside the timer."""
    context = _SequencePruning(tree, alignment, model, "likelihood", rate_mixture)
    return context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts


for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
rows = []
for ntips, seed, gamma in [
    (30, 11, False),
    (30, 19, True),
    (100, 11, False),
    (100, 23, False),
]:
    truth = toytree.rtree.unittree(ntips, seed=seed).unroot()
    for node in truth:
        node._dist *= 0.2
    truth._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    alignment = truth.pcm.simulate_sequence_alignment(
        1000, model=model, rate_mixture=mix, seed=seed, return_type="alignment"
    )
    start = truth.mod.move_nni_n(n=3, mode="walk", seed=seed)
    start_text = start.write(dist_formatter="%.17g")
    for rep in range(-1, 3):
        for mode in ("reference", "compiled") if rep % 2 else ("compiled", "reference"):
            quartet.screen_candidate = reference if mode == "reference" else production
            begin = time.perf_counter()
            with warnings.catch_warnings(record=True) as caught:
                result = toytree.infer.search_sequence_tree(
                    start,
                    alignment,
                    model=model,
                    rate_mixture=mix,
                    max_evaluations=1000,
                    max_refits=100,
                    max_rounds=10,
                    full=True,
                )
            elapsed = time.perf_counter() - begin
            rescored = rescore(result["tree"], alignment, model=model, rate_mixture=mix)
            np.testing.assert_allclose(
                rescored, result["log_likelihood"], rtol=0, atol=1e-7
            )
            assert start.write(dist_formatter="%.17g") == start_text
            if rep >= 0:
                rows.append(
                    dict(
                        ntips=ntips,
                        seed=seed,
                        gamma=gamma,
                        rep=rep,
                        mode=mode,
                        seconds=elapsed,
                        score=result["log_likelihood"],
                        tree=result["tree"].write(dist_formatter="%.17g"),
                        topology=result["tree"].get_topology_id(),
                        truth_topology=truth.get_topology_id(),
                        rf_to_truth=result["tree"].distance.get_treedist_rf(truth),
                        stop=result["stop_reason"],
                        errors=result["errors"],
                        proposals=result["proposals"],
                        full_refits=result["full_refits"],
                        screened=int((result["history"].status == "screened").sum()),
                        warnings=[str(w.message) for w in caught],
                    )
                )
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2) + "\n"
                )
                print(ntips, gamma, mode, elapsed, result["stop_reason"], flush=True)
