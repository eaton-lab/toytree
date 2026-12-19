"""Paired default-audit searches with unchanged SciPy optimization and checks."""

import json
import os
from pathlib import Path

from toytree.infer.src.search._sequence_nni import LocalNNI
from validation.local_optimizer.evaluate import evaluate
from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
original = LocalNNI.evaluate
rows = []
for case in [("woodmouse", "distance", "small"), ("laurasiatherian", "73", "large")]:
    for rep in range(-1, 3):
        for mode in ("reference", "compiled") if rep % 2 else ("compiled", "reference"):
            LocalNNI.evaluate = original if mode == "reference" else evaluate
            row = run(case, False)
            if rep >= 0:
                row.update(rep=rep, mode=mode)
                rows.append(row)
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2) + "\n"
                )
                print(case[0], mode, row["seconds"], row["status"], flush=True)
LocalNNI.evaluate = original
