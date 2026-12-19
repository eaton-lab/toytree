"""Paired complete local fits, including independent verification, at fixed inputs."""

import json
import os
import time
from pathlib import Path

os.environ["TOYTREE_NNI_BACKEND"] = "numba"
os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
from validation.inference_cleanup.import_snapshot import load_snapshot
Reference = load_snapshot('validation.nni_probe_cache.reference').LocalNNI

BASE = Path(__file__).resolve().parent
rows = []
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
for mixture in (None, toytree.infer.SiteRateMixture.discrete_gamma(0.7)):
    tree = toytree.rtree.unittree(30, seed=4).unroot()
    for node in tree:
        node._dist *= 0.4
    tree._update()
    alignment = tree.pcm.simulate_sequence_alignment(
        2000, model=model, rate_mixture=mixture, seed=8, return_type="alignment"
    )
    cache = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=mixture, backend="numba"
    )
    locals = list(cache.neighborhoods())[:6]

    def run(function):
        """Fit the same six candidate neighborhoods with the selected method."""
        return [function(local, 10, 500, 1e-6) for local in locals]

    old = run(Reference.fit)
    new = run(LocalNNI.fit)
    for a, b in zip(old, new):
        np.testing.assert_allclose(a[0], b[0], rtol=0, atol=1e-12)
        np.testing.assert_allclose(a[1], b[1], rtol=0, atol=1e-7)
    for rep in range(3):
        for mode in ("before", "after") if rep % 2 == 0 else ("after", "before"):
            start = time.perf_counter()
            for repeat in range(10):
                run(Reference.fit if mode == "before" else LocalNNI.fit)
            row = dict(
                categories=1 if mixture is None else 4,
                mode=mode,
                rep=rep,
                seconds=time.perf_counter() - start,
                fits=60,
            )
            rows.append(row)
            (BASE / "local-fits.json").write_text(json.dumps(rows, indent=2) + "\n")
            print(row, flush=True)
