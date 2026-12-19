"""Compare full scalar optimizations with identical factors and Newton rules."""

import json
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache, edge_data
from validation.stable_search_profile.candidate_coordinate import optimize
from validation.inference_cleanup.import_snapshot import load_snapshot
old = load_snapshot('validation.stable_search_profile.reference_coordinate').optimize

model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
alignment = toytree.io.read_alignment(
    "validation/empirical_search/laurasiatherian.fasta"
)
tree = toytree.infer.infer_distance_tree(alignment)
rows = []
for mixture in (None, toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)):
    cache = CoordinateCache(tree, alignment, model, rate_mixture=mixture)
    cases = []
    for node in tree[:6]:
        data = edge_data(cache, node.idx, node.up.idx)
        args = (node.dist, 10.0, data)
        first = old(*args)
        second = optimize(*args)
        np.testing.assert_array_equal(first, second)
        cases.append(args)
    for rep in range(3):
        for name, fun in (
            [("old", old), ("new", optimize)]
            if rep % 2 == 0
            else [("new", optimize), ("old", old)]
        ):
            start = time.perf_counter()
            for _ in range(100):
                for args in cases:
                    fun(*args)
            rows.append(
                dict(
                    categories=1 if mixture is None else 4,
                    mode=name,
                    rep=rep,
                    seconds=time.perf_counter() - start,
                )
            )
print(json.dumps(rows, indent=2))
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
