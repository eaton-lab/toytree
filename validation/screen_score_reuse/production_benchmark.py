"""Time the public search call alone; independently check endpoints afterwards."""

import json
import os
import time
from pathlib import Path

import toytree
from toytree.infer.src.search import _sequence_quartet as quartet
from toytree.infer.src.search._sequence_quartet import screen_candidate as sweep
from validation.quartet_strategy.instrument import instrument
from validation.inference_cleanup.import_snapshot import load_snapshot
old_screen = load_snapshot('validation.screen_score_reuse.reference_screen').screen_candidate
from validation.search_audit_cost.worker import run

os.sched_setaffinity(0, {2})
objective = sweep
reference = old_screen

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
        for rep in range(-3, 9):
            for mode in (
                ("reference", "compiled") if rep % 2 else ("compiled", "reference")
            ):
                quartet.screen_candidate = (
                    reference if mode == "reference" else objective
                )
                row = run(case, False)
                if rep >= 0:
                    row.update(mode=mode, rep=rep, api_seconds=api_seconds[-1])
                    rows.append(row)
                    (base / "production-sweep.json").write_text(
                        json.dumps(rows, indent=2) + "\n"
                    )
                    print(case[0], mode, row["api_seconds"], row["status"], flush=True)
    profiles = []
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for mode in ("reference", "compiled"):
            quartet.screen_candidate = reference if mode == "reference" else objective
            with instrument() as counts:
                row = run(case, False)
            profiles.append(
                dict(dataset=case[0], mode=mode, work=dict(counts), result=row)
            )
    (base / "production-sweep-work.json").write_text(
        json.dumps(profiles, indent=2) + "\n"
    )
finally:
    toytree.infer.search_sequence_tree_joint = original
    quartet.screen_candidate = reference
