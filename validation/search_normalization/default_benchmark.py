"""Time the public search call alone; independently check endpoints afterwards."""

import json
import os
import time
from pathlib import Path

import toytree
from validation.search_audit_cost.worker import run
from validation.inference_cleanup.import_snapshot import load_snapshot
baseline = load_snapshot('validation.search_normalization.reference_joint').search_sequence_tree_joint

objective = toytree.infer.search_sequence_tree_joint
reference = baseline

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numpy"
os.environ["TOYTREE_BRANCH_BACKEND"] = "scipy"
os.environ["TOYTREE_NNI_STRATEGY"] = "checked"
os.environ["TOYTREE_NNI_BATCHING"] = "off"
os.environ["TOYTREE_JOINT_STARTS"] = "all"
base = Path(__file__).parent
original = objective
selected = reference
api_seconds = []


def timed(*args, **kwargs):
    """Measure only the public search call, excluding external verification."""
    begin = time.perf_counter()
    try:
        return selected(*args, **kwargs)
    finally:
        api_seconds.append(time.perf_counter() - begin)


toytree.infer.search_sequence_tree_joint = timed
rows = []
try:
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for rep in range(-1, 3):
            for mode in (
                ("reference", "compiled") if rep % 2 else ("compiled", "reference")
            ):
                selected = reference if mode == "reference" else objective
                row = run(case, False)
                if rep >= 0:
                    row.update(mode=mode, rep=rep, api_seconds=api_seconds[-1])
                    rows.append(row)
                    (base / "default.json").write_text(
                        json.dumps(rows, indent=2) + "\n"
                    )
                    print(case[0], mode, row["api_seconds"], row["status"], flush=True)
finally:
    toytree.infer.search_sequence_tree_joint = original
