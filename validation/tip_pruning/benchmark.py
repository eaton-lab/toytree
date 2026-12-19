"""Compare identical pruning contexts with and without tip contribution lookup."""

import json
import os
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.tip_pruning import candidate, reference

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
rows = []
for size in (30, 100, 300):
    tree = toytree.rtree.unittree(size, seed=4).unroot()
    for node in tree:
        node._dist *= 0.4
    tree._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    alignment = tree.pcm.simulate_sequence_alignment(
        2000, model=model, seed=8, return_type="alignment"
    )
    context = _SequencePruning(tree, alignment, model, "likelihood")
    codes = np.sum(
        context._partials[: tree.ntips] * np.array([1, 2, 4, 8]), axis=2
    ).astype(np.uint8)

    def prepared_forward(*args):
        """Supply immutable tip masks prepared once per alignment."""
        return candidate.forward(*args, codes)

    lengths = np.array([n.dist for n in tree])
    for gradient in (False, True):
        expected = None
        for rep in range(-1, 5):
            for name in (
                ("reference", "candidate") if rep % 2 else ("candidate", "reference")
            ):
                context._workspace.forward = (
                    reference.forward if name == "reference" else prepared_forward
                )
                start = time.perf_counter()
                for _ in range(20):
                    result = context.evaluate(lengths, gradient)
                elapsed = (time.perf_counter() - start) / 20
                if expected is None:
                    expected = result
                np.testing.assert_array_equal(expected[0], result[0])
                if gradient:
                    np.testing.assert_array_equal(expected[1], result[1])
                if rep >= 0:
                    rows.append(
                        dict(
                            taxa=size,
                            gradient=gradient,
                            mode=name,
                            rep=rep,
                            seconds=elapsed,
                        )
                    )
        print(size, gradient, flush=True)
Path(__file__).with_name("prepared.json").write_text(json.dumps(rows, indent=2) + "\n")
