"""Paired warmed full-search measurements with prepared tip masks."""

import json
import os
from pathlib import Path

import numpy as np

from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace
from validation.empirical_search.study import run
from validation.tip_pruning import candidate

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
original = PruningWorkspace.__init__


def prepared(self, context, forward, reverse):
    """Prepare codes once, preserving all other workspace behavior."""
    original(self, context, forward, reverse)
    codes = np.sum(context._partials[: context.ntips] * [1, 2, 4, 8], axis=2).astype(
        np.uint8
    )
    self.forward = lambda *args: candidate.forward(*args, codes)


rows = []
for rep in range(-1, 3):
    for mode in ("reference", "candidate") if rep % 2 else ("candidate", "reference"):
        PruningWorkspace.__init__ = original if mode == "reference" else prepared
        row = run(("laurasiatherian", "73", "large"))
        if rep >= 0:
            row.update(mode=mode, rep=rep)
            rows.append(row)
            print(mode, rep, row["seconds"], flush=True)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
