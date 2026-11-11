"""Identify repeated fit inputs; this instrumentation is outside timing studies."""

import json
import os
from pathlib import Path

import numpy as np

from toytree.infer.src.search import sequence_joint_search
from toytree.infer.src.search import sequence_search
from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
os.environ["TOYTREE_JOINT_STARTS"] = "first_verified"
original = sequence_joint_search.fit_sequence_tree
records = []
previous = []


def signature(tree, model, mix):
    """Compare topology, ordered distances, model and rate mixture exactly."""
    names = sorted(tree.get_tip_labels())
    distances = (
        tree.distance.get_tip_distance_matrix(df=True).loc[names, names].to_numpy()
    )
    return (
        tree.get_topology_id(),
        distances,
        model.q_matrix,
        model.base_frequencies,
        np.array(mix.rates) if mix is not None else np.ones(1),
        np.array(mix.weights) if mix is not None else np.ones(1),
    )


def same(a, b):
    """Compare exact fit inputs, including model and edge values."""
    return a[0] == b[0] and all(np.array_equal(x, y) for x, y in zip(a[1:], b[1:]))


def traced(tree, alignment, **kwargs):
    """Record verified prior outputs that exactly match a new fit's inputs."""
    before = signature(tree, kwargs["model"], kwargs.get("rate_mixture"))
    matches = [i for i, x in enumerate(previous) if same(before, x)]
    result = original(tree, alignment, **kwargs)
    after = signature(result["tree"], result["fitted_model"], result["rate_mixture"])
    records.append(
        dict(
            stage="joint" if kwargs.get("fit_parameters") else "branches",
            previous_output_matches=matches,
            output_unchanged=same(before, after),
            score=result["log_likelihood"],
        )
    )
    previous.append(after)
    return result


sequence_joint_search.fit_sequence_tree = traced
sequence_search.fit_sequence_tree = traced
try:
    endpoint = run(("laurasiatherian", "73", "large"), False)
finally:
    sequence_joint_search.fit_sequence_tree = original
    sequence_search.fit_sequence_tree = original
Path(__file__).with_suffix(".json").write_text(
    json.dumps(dict(fits=records, endpoint=endpoint), indent=2) + "\n"
)
print(json.dumps(records, indent=2))
