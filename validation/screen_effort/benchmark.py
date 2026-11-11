"""Time the public search call alone; independently check endpoints afterwards."""

import json
import os
import time
from pathlib import Path

import toytree
from toytree.infer.src.search import _sequence_quartet as quartet
from validation.screen_effort.quartet2 import sweep as sweep2
from validation.screen_effort.quartet4 import sweep as sweep4
from validation.search_audit_cost.worker import run

objectives = {"cap2": sweep2, "cap4": sweep4}
reference = quartet.sweep

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
os.environ["TOYTREE_JOINT_STARTS"] = "first_verified"
base = Path(__file__).parent
original = toytree.infer.search_sequence_tree_joint
api_seconds = []


def timed(*args, **kwargs):
    """Measure only the public search call, excluding external verification."""
    begin = time.perf_counter()
    try:
        return original(*args, **kwargs)
    finally:
        api_seconds.append(time.perf_counter() - begin)


toytree.infer.search_sequence_tree_joint = timed
rows = []
try:
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for rep in range(-2, 5):
            for mode in (
                ("reference", "cap2", "cap4")
                if rep % 2
                else ("cap4", "cap2", "reference")
            ):
                quartet.sweep = reference if mode == "reference" else objectives[mode]
                row = run(case, False)
                if rep >= 0:
                    row.update(mode=mode, rep=rep, api_seconds=api_seconds[-1])
                    rows.append(row)
                    (base / "production.json").write_text(
                        json.dumps(rows, indent=2) + "\n"
                    )
                    print(case[0], mode, row["api_seconds"], row["status"], flush=True)
finally:
    toytree.infer.search_sequence_tree_joint = original
    quartet.sweep = reference
