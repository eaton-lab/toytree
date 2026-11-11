"""Paired fully verified searches, then separately instrumented work counts."""

import json
import os
from pathlib import Path

from toytree.infer.src.search._sequence_nni import LocalNNI
from validation.search_audit_cost.worker import run

from .candidate import COUNTERS
from .candidate import screened_fit as fit
from .instrument import instrument

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
base = Path(__file__).parent
original = LocalNNI.fit
rows = []
try:
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for rep in range(-1, 3):
            for mode in ("reference", "screen") if rep % 2 else ("screen", "reference"):
                LocalNNI.fit = original if mode == "reference" else fit
                COUNTERS.clear()
                row = run(case, False)
                if rep >= 0:
                    row.update(rep=rep, mode=mode, counters=dict(COUNTERS))
                    rows.append(row)
                    (base / "screen.json").write_text(json.dumps(rows, indent=2) + "\n")
                    print(case[0], mode, row["seconds"], row["status"], flush=True)
    profiles = []
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for mode in ("reference", "screen"):
            LocalNNI.fit = original if mode == "reference" else fit
            with instrument() as counts:
                row = run(case, False)
            profiles.append(
                dict(dataset=case[0], mode=mode, work=dict(counts), result=row)
            )
    (base / "screen-work.json").write_text(json.dumps(profiles, indent=2) + "\n")
finally:
    LocalNNI.fit = original
