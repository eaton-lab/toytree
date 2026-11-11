"""Compare fully verified fits with only the callback changed."""

import json
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
from validation.quartet_strategy.candidate import COUNTERS, fit

original = LocalNNI.fit
rows = []
for family in ("JC69", "HKY85"):
    tree = toytree.rtree.unittree(12, seed=12).unroot()
    for node in tree:
        node._dist *= 0.2
    tree._update()
    options = (
        {} if family == "JC69" else dict(kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3])
    )
    model = toytree.infer.NucleotideModel(family, **options)
    alignment = tree.pcm.simulate_sequence_alignment(
        1000, model=model, seed=8, return_type="alignment"
    )
    cache = EdgeLikelihoodCache(tree, alignment, model, "likelihood", backend="numba")
    proposals = list(cache.neighborhoods())[:8]
    for rep in range(-1, 3):
        for mode in ("reference", "compiled") if rep % 2 else ("compiled", "reference"):
            LocalNNI.fit = original if mode == "reference" else fit
            COUNTERS.clear()
            begin = time.perf_counter()
            scores = []
            for proposal in proposals:
                lengths, score = proposal.fit(10.0, 200, 1e-7)
                checked = proposal.evaluate(lengths)[0]
                np.testing.assert_allclose(score, checked, rtol=0, atol=1e-7)
                scores.append(score)
            elapsed = time.perf_counter() - begin
            if rep >= 0:
                rows.append(
                    dict(
                        model=family,
                        mode=mode,
                        rep=rep,
                        seconds=elapsed,
                        scores=scores,
                        counters=dict(COUNTERS),
                    )
                )
                print(family, mode, elapsed, flush=True)
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
LocalNNI.fit = original
