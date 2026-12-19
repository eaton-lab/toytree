"""Support-only mapping, independent of branch-length summaries."""

from collections import Counter

import numpy as np

from toytree.infer.src.trees.consensus import _split_nodes
from toytree.utils import ToytreeError


def validate_support_method(support_method):
    """Reject unsupported support measures before running inference."""
    if support_method not in ("fbp", "tbe", "fbp,tbe"):
        raise ToytreeError("support_method must be 'fbp', 'tbe', or 'fbp,tbe'.")
    return support_method


def map_split_support(target, replicates, support_method="fbp"):
    """Copy target and annotate unrooted internal edges with FBP or TBE.

    TBE is 1 - mean(minimum transfer distance)/(p - 1), where p is the
    smaller target split size. Transfer distance is the smaller symmetric
    difference against either orientation of a replicate split. All replicate
    edges, including terminal edges, participate. Terminal edges bound the
    minimum by p - 1, including for unresolved replicate trees. Neither method
    uses branch lengths or counts duplicated basal/unary splits twice.
    """
    support_method = validate_support_method(support_method)
    combined = support_method == "fbp,tbe"
    names = frozenset(target.get_tip_labels())
    if len(names) != target.ntips:
        raise ToytreeError("Support requires unique tip names.")
    replicates = list(replicates)
    counts = Counter()
    masks = []
    bits = {name: 1 << idx for idx, name in enumerate(sorted(names))}
    for tree in replicates:
        if tree.ntips != len(names) or frozenset(tree.get_tip_labels()) != names:
            raise ToytreeError("Replicate and target tip sets must match uniquely.")
        splits = _split_nodes(tree, names)
        if support_method != "tbe":
            counts.update(splits.keys())
        if support_method != "fbp":
            masks.append(tuple(sum(bits[name] for name in split) for split in splits))
    result = target.copy()
    if combined:
        result.edge_features.update(("fbp", "tbe"))
    for node in result:
        node.support = np.nan
        if combined:
            node.fbp = node.tbe = np.nan
    if replicates:
        for split, nodes in _split_nodes(result, names).items():
            p = min(len(split), len(names) - len(split))
            if p <= 1:
                continue
            fbp = counts[split] / len(replicates)
            support = fbp
            if support_method != "fbp":
                target_mask = sum(bits[name] for name in split)
                total = 0
                for edges in masks:
                    best = p - 1
                    for edge in edges:
                        difference = (target_mask ^ edge).bit_count()
                        best = min(best, difference, len(names) - difference)
                        if best == 0:
                            break
                    total += best
                support = 1.0 - total / (len(replicates) * (p - 1))
            for node in nodes:
                if not node.is_leaf():
                    node.support = fbp if combined else support
                    if combined:
                        node.fbp, node.tbe = fbp, support
    return result
