"""Paired default-audit searches with unchanged SciPy optimization and checks."""

import json
import os
from pathlib import Path

from toytree.infer.src.likelihood import sequence_tree
from validation.joint_conditioning.candidate import joint_fit
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.joint_conditioning.reference_parameters').joint_fit
from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
original = sequence_tree.joint_fit
rows = []
for case in [("woodmouse", "distance", "small"), ("laurasiatherian", "73", "large")]:
    for rep in range(-1, 3):
        for mode in ("reference", "scaled") if rep % 2 else ("scaled", "reference"):
            sequence_tree.joint_fit = reference if mode == "reference" else joint_fit
            row = run(case, False)
            if rep >= 0:
                row.update(rep=rep, mode=mode)
                rows.append(row)
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2) + "\n"
                )
                print(case[0], mode, row["seconds"], row["status"], flush=True)
sequence_tree.joint_fit = original
