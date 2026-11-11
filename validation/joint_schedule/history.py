"""Measure larger L-BFGS histories with unchanged starts and verification."""

import json
import os
import time
from pathlib import Path

import toytree
from toytree.infer.src.likelihood import _sequence_parameters as parameters
from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
original = parameters._joint_minimize
original_search = None
memory = 10


def minimize(fun, x0, **kwargs):
    """Change only the number of retained correction pairs."""
    if kwargs["method"] == "L-BFGS-B":
        kwargs["options"] = dict(kwargs["options"], maxcor=memory)
    return original(fun, x0, **kwargs)



original_search = toytree.infer.search_sequence_tree_joint
elapsed = []


def timed(*args, **kwargs):
    """Time the public search call without external rescoring."""
    before = time.perf_counter()
    try:
        return original_search(*args, **kwargs)
    finally:
        elapsed.append(time.perf_counter() - before)


parameters._joint_minimize = minimize
toytree.infer.search_sequence_tree_joint = timed
rows = []
try:
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for rep in range(-1, 3):
            for memory in (10, 20, 50) if rep % 2 else (50, 20, 10):
                row = run(case, False)
                if rep >= 0:
                    row.update(memory=memory, rep=rep, api_seconds=elapsed[-1])
                    rows.append(row)
                    Path(__file__).with_suffix(".json").write_text(
                        json.dumps(rows, indent=2) + "\n"
                    )
                    print(case[0], memory, elapsed[-1], row["status"], flush=True)
finally:
    parameters._joint_minimize = original
    toytree.infer.search_sequence_tree_joint = original_search
