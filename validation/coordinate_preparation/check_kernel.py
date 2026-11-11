"""Check spectral edge scores and curvature against full pruning and differences."""

import json
import os
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_coordinate import (
    CoordinateCache as CompiledEdges,
)
from toytree.infer.src.likelihood._sequence_coordinate import (
    edge_data,
)
from toytree.infer.src.likelihood._sequence_coordinate_numba import point
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

rows = []
tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
alignment = toytree.Alignment.from_string(
    ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-"
)
for family in ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]:
    options = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    for mixture in [None, toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])]:
        cache = CompiledEdges(tree, alignment, model, rate_mixture=mixture)
        context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
        worst = 0.0
        for child in range(tree.nnodes - 1):
            data = edge_data(cache, child, tree[child].up.idx)
            for length in [0.0, 1e-12, 1e-6, 0.1, 1.0, 10.0]:
                values = np.array([n.dist for n in tree])
                values[child] = length
                actual, first, second = point(length, data)
                sites, gradient = context.evaluate(values, True)
                expected = -float(sites @ context.counts) / context.nsites
                if not np.isfinite(expected):
                    assert not np.isfinite(actual)
                    continue
                np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=1e-12)
                np.testing.assert_allclose(
                    first, -gradient[child] / context.nsites, atol=1e-9, rtol=1e-8
                )
                if length >= 0.1:
                    h = 1e-5
                    low = point(length - h, data)[1]
                    high = point(length + h, data)[1]
                    np.testing.assert_allclose(
                        second, (high - low) / (2 * h), atol=1e-7, rtol=1e-5
                    )
                worst = max(worst, abs(actual - expected))
        rows.append(dict(family=family, mixture=mixture is not None, max_error=worst))
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
print("Spectral objectives, derivatives and curvature checks passed.")
