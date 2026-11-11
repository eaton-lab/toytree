"""Paired warmed full-search measurements with reverse normalization reuse."""

import json
import os
from pathlib import Path

from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace
from validation.empirical_search.study import run
from validation.scalar_reverse import candidate, reference

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
original = PruningWorkspace.__init__


def prepared(self, context, forward, reverse):
    """Swap only the reverse kernel, preserving workspace behavior."""
    original(self, context, forward, reverse)
    self.reverse = candidate.reverse


def baseline(self, context, forward, reverse):
    """Keep the old kernel available after production adopts the candidate."""
    original(self, context, forward, reverse)
    self.reverse = reference.reverse


rows = []
for rep in range(-1, 3):
    for mode in ("reference", "candidate") if rep % 2 else ("candidate", "reference"):
        PruningWorkspace.__init__ = baseline if mode == "reference" else prepared
        row = run(("laurasiatherian", "73", "large"))
        if rep >= 0:
            row.update(mode=mode, rep=rep)
            rows.append(row)
            print(mode, rep, row["seconds"], flush=True)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
