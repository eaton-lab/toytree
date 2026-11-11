"""UPGMA inference using original cluster membership weights."""

import numpy as np
import pandas as pd

from toytree import Node, ToyTree

from ._distance_inference import finish_tree, validate_matrix

__all__ = ["upgma_tree"]


def upgma_tree(data: np.ndarray | pd.DataFrame) -> ToyTree:
    """Return an ultrametric UPGMA ToyTree from a distance matrix.

    Matrix and label requirements match neighbor_joining_tree, but one or
    more taxa are accepted. Merge distances are weighted by the numbers of
    original tips, and merge ages are half the distances. Ties select the
    first pair in active matrix order. Input data are never modified.

    UPGMA assumes clocklike distances. Exact-zero internal edges contract;
    a resulting multifurcating root is still the UPGMA time origin, although
    ToyTree.is_rooted() uses a bifurcating-root convention.
    """
    arr, labels, scale = validate_matrix(data)
    nodes = [Node(name=name) for name in labels]
    counts = np.ones(len(nodes))
    heights = np.zeros(len(nodes))
    while len(nodes) > 1:
        n = len(nodes)
        rows, cols = np.triu_indices(n, 1)
        best = np.argmin(arr[rows, cols])
        i, j = rows[best], cols[best]
        age = arr[i, j] / 2
        parent = Node()
        for index in (i, j):
            nodes[index]._dist = float(age - heights[index])
            parent._add_child(nodes[index])
        keep = [k for k in range(n) if k not in (i, j)]
        weight = counts[i] / (counts[i] + counts[j])
        distances = weight * arr[i, keep] + (1 - weight) * arr[j, keep]
        reduced = np.zeros((n - 1, n - 1))
        reduced[:-1, :-1] = arr[np.ix_(keep, keep)]
        reduced[-1, :-1] = reduced[:-1, -1] = distances
        arr = reduced
        nodes = [nodes[k] for k in keep] + [parent]
        counts = np.r_[counts[keep], counts[i] + counts[j]]
        heights = np.r_[heights[keep], age]
    return finish_tree(nodes[0], scale)
