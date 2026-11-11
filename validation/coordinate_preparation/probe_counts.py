"""Count local NNI objective calls by purpose, without relaxing any checks."""

import json
import os
from collections import Counter
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_NNI_BACKEND"] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
from toytree.infer.src.search import _sequence_nni as module
from validation.empirical_search.study import run

run(("woodmouse", "distance", "small"))
counters = Counter()
phase = "other"
evaluate = module.LocalNNI.evaluate
minimize = module.minimize
adaptive = module.adaptive_derivative


def counted(self, lengths, gradient=True):
    """Count each likelihood call with its actual gradient request."""
    counters[f"{phase}:gradient={gradient}"] += 1
    return evaluate(self, lengths, gradient)


def wrapped(function, label):
    """Keep nested optimizer and numerical-probe phases distinct."""

    def call(*args, **kwargs):
        global phase
        old = phase
        phase = label
        try:
            return function(*args, **kwargs)
        finally:
            phase = old

    return call


module.LocalNNI.evaluate = counted
module.minimize = wrapped(minimize, "optimizer")
module.adaptive_derivative = wrapped(adaptive, "numerical_derivative")
result = run(("laurasiatherian", "73", "large"))
assert result["status"] == "returned", result
record = dict(
    counts=dict(counters),
    score=result["score"],
    topology_id=result["topology_id"],
    proposals=result["proposals"],
    full_refits=result["full_refits"],
    stop=result["stop"],
)
Path(__file__).with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps(record, indent=2))
