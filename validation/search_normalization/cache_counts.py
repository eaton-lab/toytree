"""Count constructed likelihood caches separately from timing runs."""

import json
import os
from pathlib import Path

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.search_audit_cost.worker import run
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.search_normalization.reference_joint').search_sequence_tree_joint

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
os.environ["TOYTREE_JOINT_STARTS"] = "first_verified"
original_search = toytree.infer.search_sequence_tree_joint
original_init = EdgeLikelihoodCache.__init__
count = 0


def counted(self, *args, **kwargs):
    """Count real cache construction, not normalization-only state objects."""
    global count
    count += 1
    original_init(self, *args, **kwargs)


rows = []
try:
    EdgeLikelihoodCache.__init__ = counted
    for case in [
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ]:
        for mode, function in [
            ("reference", reference),
            ("production", original_search),
        ]:
            count = 0
            toytree.infer.search_sequence_tree_joint = function
            result = run(case, False)
            rows.append(
                dict(
                    dataset=case[0],
                    mode=mode,
                    caches=count,
                    score=result["score"],
                    full_refits=result["full_refits"],
                    proposals=result["proposals"],
                )
            )
finally:
    EdgeLikelihoodCache.__init__ = original_init
    toytree.infer.search_sequence_tree_joint = original_search
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
print(json.dumps(rows, indent=2))
