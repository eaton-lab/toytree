"""Warm matched compiled transition timing; no likelihood/search claims."""

import json
import time
from pathlib import Path

import numpy as np

from toytree.infer import NucleotideModel
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions
from validation.inference_cleanup.import_snapshot import load_snapshot
old = load_snapshot('validation.short_branch_transitions.reference_numba').checked_transitions

model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3])
rows = []
for scale in (0.001, 0.1):
    lengths = np.linspace(scale, 2 * scale, 1000)
    args = (lengths, np.ones(1), model._eigenvalues, model._eigenvectors, model._pi)
    old(*args)
    checked_transitions(*args)
    for rep in range(3):
        for name, function in (
            [("old", old), ("new", checked_transitions)]
            if rep % 2 == 0
            else [("new", checked_transitions), ("old", old)]
        ):
            start = time.perf_counter()
            for _ in range(1000):
                matrices, status = function(*args)
                assert status == 0
            rows.append(
                dict(
                    scale=scale,
                    mode=name,
                    repetition=rep,
                    seconds=time.perf_counter() - start,
                )
            )
print(json.dumps(rows, indent=2))
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
