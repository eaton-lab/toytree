"""UPGMA inference using original cluster membership weights."""

import numpy as np
import pandas as pd

from toytree import Node, ToyTree
from toytree.infer.src.distance._distance_inference import (
    _minimum_pair,
    finish_tree,
    validate_matrix,
)

__all__ = ["matrix_to_upgma"]


def matrix_to_upgma(data: np.ndarray | pd.DataFrame) -> ToyTree:
    """Return an ultrametric UPGMA ToyTree from a distance matrix.

    Matrix and label requirements match matrix_to_nj, but one or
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
    active = np.arange(len(nodes))
    while len(nodes) > 1:
        n = len(nodes)
        i, j = _minimum_pair(arr, active)
        si, sj = active[i], active[j]
        age = arr[si, sj] / 2
        parent = Node()
        for index in (i, j):
            nodes[index]._dist = float(age - heights[index])
            parent._add_child(nodes[index])
        keep = [k for k in range(n) if k not in (i, j)]
        weight = counts[i] / (counts[i] + counts[j])
        slots = active[keep]
        distances = weight * arr[si, slots] + (1 - weight) * arr[sj, slots]
        arr[si, slots] = arr[slots, si] = distances
        arr[si, si] = 0
        active = np.r_[slots, si]
        nodes = [nodes[k] for k in keep] + [parent]
        counts = np.r_[counts[keep], counts[i] + counts[j]]
        heights = np.r_[heights[keep], age]
    return finish_tree(nodes[0], scale)
