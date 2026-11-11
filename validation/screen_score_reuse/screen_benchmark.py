"""Isolate complete neighborhood screening, excluding cache construction."""

import json
import os
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.screen_score_reuse.candidate import screen_candidate as candidate
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.screen_score_reuse.reference_screen').screen_candidate

os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
rows = []
for gamma in (False, True):
    tree = toytree.rtree.unittree(30, seed=19).unroot()
    for node in tree:
        node._dist *= 0.2
    tree._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    aln = tree.pcm.simulate_sequence_alignment(
        1000, model=model, rate_mixture=mix, seed=19, return_type="alignment"
    )
    cache = EdgeLikelihoodCache(tree, aln, model, rate_mixture=mix, backend="numba")
    locals_ = list(cache.neighborhoods())
    expected = [reference(local, 10) for local in locals_]
    for rep in range(-2, 7):
        for name in (
            ("reference", "candidate") if rep % 2 else ("candidate", "reference")
        ):
            function = reference if name == "reference" else candidate
            begin = time.perf_counter()
            outputs = [function(local, 10) for local in locals_]
            seconds = time.perf_counter() - begin
            for a, b in zip(expected, outputs):
                assert (a is None) == (b is None)
                if a is not None:
                    np.testing.assert_array_equal(a[0], b[0])
                    np.testing.assert_allclose(a[1], b[1], rtol=0, atol=1e-7)
            if rep >= 0:
                rows.append(
                    dict(
                        gamma=gamma,
                        mode=name,
                        rep=rep,
                        seconds=seconds,
                        candidates=len(locals_),
                    )
                )
    print(gamma, "complete", flush=True)
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
