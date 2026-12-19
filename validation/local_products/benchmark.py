"""Paired local objectives, including transition and reduction work."""

import json
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.local_products import candidate, reference

rows = []
for size in (30, 100):
    tree = toytree.rtree.unittree(size, seed=12).unroot()
    for node in tree:
        node._dist *= 0.3
    tree._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    for mixture in (None, toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)):
        alignment = tree.pcm.simulate_sequence_alignment(
            2000, model=model, rate_mixture=mixture, seed=8, return_type="alignment"
        )
        cache = EdgeLikelihoodCache(
            tree, alignment, model, "likelihood", mixture, backend="numba"
        )
        local = next(cache.neighborhoods())
        expected = None
        for rep in range(-1, 5):
            for mode in (
                ("reference", "candidate") if rep % 2 else ("candidate", "reference")
            ):
                cache._kernel = (
                    reference.local if mode == "reference" else candidate.local
                )
                start = time.perf_counter()
                for _ in range(100):
                    result = local.evaluate(local.start)
                elapsed = (time.perf_counter() - start) / 100
                if expected is None:
                    expected = result
                np.testing.assert_array_equal(expected[0], result[0])
                np.testing.assert_allclose(
                    expected[1], result[1], rtol=1e-12, atol=1e-10
                )
                if rep >= 0:
                    rows.append(
                        dict(
                            taxa=size,
                            categories=1 if mixture is None else 4,
                            mode=mode,
                            rep=rep,
                            seconds=elapsed,
                        )
                    )
        print(size, mixture, flush=True)
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
