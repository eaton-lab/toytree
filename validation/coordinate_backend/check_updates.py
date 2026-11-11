"""Independently check lazy messages after arbitrary repeated edge changes."""

import json
import os
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_coordinate import CoordinateCache as IncrementalEdges
from toytree.infer.src.likelihood._sequence_coordinate import edge_data
from toytree.infer.src.likelihood._sequence_coordinate_numba import point
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

rng = np.random.default_rng(42)
records = []
for shape in [
    "((a:.1,b:.2):.3,c:.1,d:.2);",
    "(((a:.1,b:.2):.3):.1,(c:.1,d:.2):.2):1;",
    "(a:.1,b:.2,c:.3,d:.4);",
]:
    tree = toytree.tree(shape)
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-"
    )
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    for mixture in [None, toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])]:
        cache = IncrementalEdges(tree, alignment, model, rate_mixture=mixture)
        context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
        lengths = np.array([n.dist for n in tree])
        worst = 0.0
        for step in range(30):
            changed = int(rng.integers(tree.nnodes - 1))
            length = float(rng.uniform(0.01, 0.5))
            cache.change(changed, tree[changed].up.idx, length)
            lengths[changed] = length
            # Inspect a different edge from the changed one to expose stale messages.
            target = int(rng.integers(tree.nnodes - 1))
            data = edge_data(cache, target, tree[target].up.idx)
            value, derivative, _ = point(lengths[target], data)
            site, gradient = context.evaluate(lengths, True)
            expected = -float(site @ context.counts) / context.nsites
            np.testing.assert_allclose(value, expected, atol=1e-12, rtol=0)
            np.testing.assert_allclose(
                derivative, -gradient[target] / context.nsites, atol=1e-10, rtol=1e-9
            )
            worst = max(worst, abs(value - expected))
        records.append(
            dict(
                tree=shape,
                mixture=mixture is not None,
                max_error=worst,
                retained_messages=len(cache.messages),
            )
        )
Path(__file__).with_suffix(".json").write_text(json.dumps(records, indent=2) + "\n")
print("180 incremental changes independently checked.")
