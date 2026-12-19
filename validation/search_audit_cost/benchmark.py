"""Measure optional neighbor auditing separately from mandatory fit checks."""

import json
import os
from pathlib import Path

from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
base = Path(__file__).parent
rows = []
for case in [("woodmouse", "distance", "small"), ("laurasiatherian", "73", "large")]:
    for rep in range(-1, 3):
        for audit in (False, True) if rep % 2 else (True, False):
            row = run(case, audit)
            if rep >= 0:
                row.update(rep=rep, audit=audit)
                rows.append(row)
                (base / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
                print(case[0], audit, rep, row["seconds"], row["status"], flush=True)
