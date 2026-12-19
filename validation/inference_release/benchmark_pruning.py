"""Paired kernel timings after regressions: preserve arithmetic and alternate order."""

import json
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood import sequence_tree as module

BASE = Path(__file__).resolve().parent
namespace = vars(module).copy()
exec(
    compile(
        (BASE / "pruning_reference.py").read_text(), "pruning_reference.py", "exec"
    ),
    namespace,
)
reference = namespace["_evaluate_category"]
current = module._SequencePruning._evaluate_category
rows = []
for n in (30, 100):
    for gamma in (False, True):
        tree = toytree.rtree.baltree(n, treeheight=0.3).unroot()
        alignment = tree.pcm.simulate_sequence_alignment(
            1000, seed=415, return_type="alignment"
        )
        mixture = (
            toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
        )
        lengths = np.array([node.dist for node in tree])
        contexts, results, times = {}, {}, {"old": [], "new": []}
        for version, kernel in [("old", reference), ("new", current)]:
            module._SequencePruning._evaluate_category = kernel
            context = module._SequencePruning(
                tree, alignment, toytree.infer.NucleotideModel(), "likelihood", mixture
            )
            contexts[version] = context
            results[version] = tuple(
                x.copy() for x in context.evaluate(lengths, gradient=True)
            )
        for a, b in zip(results["old"], results["new"]):
            np.testing.assert_array_equal(a, b)
        for rep in range(3):
            for version in ("old", "new") if rep % 2 == 0 else ("new", "old"):
                module._SequencePruning._evaluate_category = (
                    reference if version == "old" else current
                )
                begin = time.perf_counter()
                for _ in range(20):
                    contexts[version].evaluate(lengths, gradient=True)
                times[version].append(time.perf_counter() - begin)
        for version in ("old", "new"):
            row = dict(
                n=n,
                gamma=gamma,
                version=version,
                seconds=times[version],
                median=float(np.median(times[version])),
            )
            rows.append(row)
            print(n, gamma, version, row["median"], flush=True)
        (BASE / "profile-benchmark.json").write_text(json.dumps(rows, indent=2))
module._SequencePruning._evaluate_category = current
