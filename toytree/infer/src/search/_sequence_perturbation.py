"""Select an exact, topology-ID ordered NNI neighbor without building them all."""

from hashlib import md5

import numpy as np

from toytree import Node


def _split(below, tips):
    """Match the name-based canonical split used by ToyTree.get_topology_id."""
    first, second = tuple(sorted(below)), tuple(sorted(tips - below))
    if (len(first), first) > (len(second), second):
        first, second = second, first
    return first, second


def _sorted_nni_moves(tree):
    """Return hash/edge/child descriptors on a validated unrooted binary tree.

    An NNI changes only its focal split. Hash the modified split collection
    exactly as get_topology_id does, preserving historical sorted sampling.
    Keep first occurrences just as the public neighborhood iterator does.
    """
    leaves = {}
    for node in tree:
        leaves[node.idx] = (
            frozenset((node.name,))
            if node.is_leaf()
            else frozenset().union(*(leaves[c.idx] for c in node.children))
        )
    tips = leaves[tree.treenode.idx]
    splits = {
        node.idx: _split(leaves[node.idx], tips) for node in tree[tree.ntips : -1]
    }
    original = md5(str(sorted(splits.values())).encode("utf-8")).hexdigest()
    moves = {}
    for node in tree[tree.ntips : -1]:
        sister = node.get_sisters()[0]
        unchanged = [value for idx, value in splits.items() if idx != node.idx]
        for child in node.children:
            changed = _split(leaves[child.idx] | leaves[sister.idx], tips)
            key = md5(str(sorted([*unchanged, changed])).encode("utf-8")).hexdigest()
            if key != original:
                moves.setdefault(key, (node.idx, child.idx))
    return [(key, *moves[key]) for key in sorted(moves)]


def _sample_nni_neighbor(tree, rng):
    """Sample with the same one integer draw and edge edits as iter_nni_n."""
    result = tree.unroot()
    moves = _sorted_nni_moves(result)
    _, edge, child = moves[int(rng.integers(len(moves)))]
    node, pick = result[edge], result[child]
    parent, sister = node.up, node.get_sisters()[0]
    for descendant in node.children:
        parent._add_child(descendant)
    parent._remove_child(node)
    replacement = Node(dist=node.dist, support=np.nan)
    parent._add_child(replacement)
    parent._remove_child(pick)
    replacement._add_child(pick)
    parent._remove_child(sister)
    replacement._add_child(sister)
    result._update()
    return result
