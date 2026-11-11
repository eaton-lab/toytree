"""Time the public search call alone; independently check endpoints afterwards."""

import json
import os
import time
from pathlib import Path

import toytree
from toytree.infer.src.search import _sequence_quartet as quartet
from toytree.infer.src.search._sequence_quartet import screen_candidate
from validation.screen_effort.instrumented import sweep as counted_sweep
from validation.search_audit_cost.worker import run

objective = screen_candidate
reference = quartet.screen_candidate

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

original_sweep = quartet.sweep
work = []


def counted(*args):
    """Collect per-coordinate evaluations without changing scalar updates."""
    values, calls, status, per_edge = counted_sweep(*args)
    work.append(per_edge.tolist())
    return values, calls, status


quartet.sweep = counted
try:
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        work.clear()
        row = run(case, False)
        rows.append(dict(dataset=case[0], work=list(work), result=row))
    (base / "work.json").write_text(json.dumps(rows, indent=2) + "\n")
finally:
    quartet.sweep = original_sweep
    toytree.infer.search_sequence_tree_joint = original
