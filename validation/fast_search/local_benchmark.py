"""Measure local search scheduling; this does not establish inference quality."""

import json
import os
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_fast_local import refine_local
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

os.sched_setaffinity(0, {2})
os.environ["TOYTREE_NNI_BACKEND"] = "numba"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
rows = []
for ntips, gamma in [(30, False), (30, True), (100, False)]:
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    truth = toytree.rtree.unittree(ntips, seed=19).unroot()
    for node in truth:
        node._dist *= 0.2
    truth._update()
    aln = truth.pcm.simulate_sequence_alignment(
        1000, model=model, rate_mixture=mix, seed=19, return_type="alignment"
    )
    start = truth.mod.move_nni_n(n=3, mode="walk", seed=19)
    cache = EdgeLikelihoodCache(start, aln, model, rate_mixture=mix, backend="numba")
    proposals = list(cache.neighborhoods())
    incumbent = cache.edge_loglikelihood(proposals[0].u, proposals[0].v) @ cache.counts
    for rep in range(-2, 5):
        for mode in ("standard", "fast") if rep % 2 else ("fast", "standard"):
            output = []
            calls0 = sum(local.evaluations for local in proposals)
            begin = time.perf_counter()
            for local in proposals:
                if mode == "standard":
                    values, score = local.fit(10, 500, 1e-6)
                else:
                    values, score, _ = refine_local(local, 10, incumbent)
                output.append((values, score))
            seconds = time.perf_counter() - begin
            calls = sum(local.evaluations for local in proposals) - calls0
            # External local scoring is excluded from timings.
            for local, (values, score) in zip(proposals, output):
                expected = local.evaluate(values, False)[0]
                np.testing.assert_allclose(score, expected, rtol=0, atol=1e-7)
            if rep >= 0:
                rows.append(
                    dict(
                        ntips=ntips,
                        gamma=gamma,
                        mode=mode,
                        rep=rep,
                        seconds=seconds,
                        evaluations=calls,
                        incumbent=incumbent,
                        scores=[x[1] for x in output],
                        lengths=[x[0].tolist() for x in output],
                    )
                )
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2) + "\n"
                )
                print(ntips, gamma, mode, seconds, flush=True)
