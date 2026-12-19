"""Audit heuristic rejection against fully optimized simulated neighborhoods."""

import json
import os
import time
from pathlib import Path

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.quartet_strategy.candidate import COUNTERS, REFERENCE, screened_fit

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
rows = []
for ntips, seed, gamma in [(30, 11, False), (30, 19, True), (100, 11, False)]:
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
    fitted = toytree.infer.fit_sequence_tree(
        start, alignment, model=model, rate_mixture=mix, full=True
    )
    cache = EdgeLikelihoodCache(
        fitted["tree"], alignment, model, rate_mixture=mix, backend="numba"
    )
    incumbent = fitted["log_likelihood"]
    began = time.perf_counter()
    for index, local in enumerate(cache.neighborhoods()):
        if time.perf_counter() - began > 300:
            rows.append(
                dict(ntips=ntips, seed=seed, gamma=gamma, status="timeout", index=index)
            )
            break
        COUNTERS.clear()
        x, score = screened_fit(local, 10, 200, 1e-7)
        screened = COUNTERS.get("screened", 0) > 0
        try:
            xr, sr = REFERENCE(local, 10, 200, 1e-7)
            row = dict(
                ntips=ntips,
                seed=seed,
                gamma=gamma,
                index=index,
                status="ok",
                incumbent=incumbent,
                screened=screened,
                screen_score=score,
                reference_score=sr,
                missed_improvement=bool(screened and sr > incumbent + 1e-6),
            )
        except Exception as exc:
            row = dict(
                ntips=ntips,
                seed=seed,
                gamma=gamma,
                index=index,
                status="reference_error",
                error=str(exc),
            )
        rows.append(row)
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
    selected = [r for r in rows if r["ntips"] == ntips and r["seed"] == seed]
    print(
        ntips,
        seed,
        gamma,
        len(selected),
        "missed",
        sum(r.get("missed_improvement", False) for r in selected),
        flush=True,
    )
