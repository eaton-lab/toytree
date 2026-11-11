"""Measure repeated objective points separately from fitting and verification."""

import json
import os
import time
from pathlib import Path

import numpy as np

from toytree.infer.src.likelihood import sequence_tree as module
from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
run(("laurasiatherian", "73", "large"), False)
original = module.joint_fit
records = []


def traced(objective, *args, **kwargs):
    """Record objective values without caching or changing their evaluation."""
    seen = {}
    rows = []

    def call(values, jac=True):
        key = (np.asarray(values).tobytes(), jac)
        before = time.perf_counter()
        result = objective(values, jac)
        rows.append(
            dict(jac=jac, seconds=time.perf_counter() - before, repeat=key in seen)
        )
        seen[key] = True
        return result

    result = original(call, *args, **kwargs)
    records.append(
        dict(
            calls=rows,
            attempts=result[1] if isinstance(result[1], dict) else str(result[1]),
        )
    )
    return result


module.joint_fit = traced
try:
    row = run(("laurasiatherian", "73", "large"), False)
finally:
    module.joint_fit = original
Path(__file__).with_suffix(".json").write_text(
    json.dumps(dict(fits=records, endpoint=row), indent=2) + "\n"
)
for i, r in enumerate(records):
    print(
        i,
        len(r["calls"]),
        sum(x["seconds"] for x in r["calls"]),
        sum(x["repeat"] for x in r["calls"]),
        sum(x["seconds"] for x in r["calls"] if x["repeat"]),
    )
