"""Shared bootstrap controls and summaries; acceptance belongs to each workflow."""

import numpy as np

from toytree.infer.src.trees._split_support import map_split_support
from toytree.infer.src.trees.consensus import consensus_tree
from toytree.utils import ToytreeError


def validate_replicates(value, minimum, message):
    """Validate replicate counts before consuming a caller's random stream."""
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (int, np.integer))
        or value < minimum
    ):
        raise ToytreeError(message)


def bootstrap_rng(seed):
    """Use the caller's generator or initialize the established NumPy stream."""
    try:
        return np.random.default_rng(seed)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("seed must initialize a NumPy Generator.") from exc


def bootstrap_consensus(trees, min_freq, support_method, *, strip_distances=False):
    """Summarize accepted topologies without changing their signed lengths.

    Exact frequencies select consensus splits regardless of the label measure.
    Distance bootstrap historically omits artificial distance summaries; retain
    the likelihood report's existing features unless explicitly requested.
    """
    if not trees:
        return None
    copies = []
    for tree in trees:
        copy = tree.copy()
        for node in copy:
            node._dist = 0.0 if node.is_root() else 1.0
        copy._update()
        copies.append(copy)
    consensus = consensus_tree(copies, min_freq=min_freq)
    if strip_distances:
        for node in consensus:
            node._dist = 0.0 if node.is_root() else 1.0
            for feature in tuple(node.__dict__):
                if feature.startswith("dist_"):
                    delattr(node, feature)
        consensus._update()
    return map_split_support(consensus, trees, support_method)
