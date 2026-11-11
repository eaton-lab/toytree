"""Shared validation and tree construction for distance inference."""

import warnings

import numpy as np
import pandas as pd

from toytree import Node, ToyTree
from toytree.utils import ToytreeError
from toytree.utils.src.labels import validate_labels


def validate_matrix(data, minimum=1):
    """Copy a real matrix; tolerate relative symmetry noise of 1e-10.

    Diagonal and absolute symmetry tolerance is 1e-12 after scaling by
    the largest distance. Accepted noise is zeroed / symmetrized.
    """
    try:
        raw = np.asarray(data)
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "distance matrix must be a rectangular numeric array."
        ) from exc
    if np.iscomplexobj(raw):
        raise ToytreeError("distance matrix must be real.")
    try:
        arr = np.array(data, dtype=float, copy=True)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("distance matrix must be numeric.") from exc
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1]:
        raise ToytreeError("distance matrix must be square and 2-dimensional.")
    if arr.shape[0] < minimum:
        raise ToytreeError(f"distance matrix requires at least {minimum} taxa.")
    if not np.isfinite(arr).all() or (arr < 0).any():
        raise ToytreeError("distance matrix must be finite and non-negative.")
    labels = list(range(len(arr)))
    if isinstance(data, pd.DataFrame):
        if not data.index.equals(data.columns):
            raise ToytreeError("DataFrame index and columns must match in order.")
        labels = list(data.index)
    labels = validate_labels(labels)
    scale = float(arr.max()) or 1.0
    arr /= scale
    if not np.allclose(np.diag(arr), 0, rtol=0, atol=1e-12):
        raise ToytreeError("distance matrix diagonal must be zero.")
    if not np.allclose(arr, arr.T, rtol=1e-10, atol=1e-12):
        raise ToytreeError("distance matrix must be symmetric.")
    arr = arr * 0.5 + arr.T * 0.5
    np.fill_diagonal(arr, 0)
    return arr, labels, scale


def finish_tree(root, scale, negative_edges="allow"):
    """Contract exactly zero internal edges without validating signed lengths."""
    tree = ToyTree(root)
    for node in list(tree):
        if node.up is not None and not node.is_leaf() and node.dist == 0:
            parent = node.up
            position = parent._children.index(node)
            parent._children = (
                parent._children[:position]
                + node._children
                + parent._children[position + 1 :]
            )
            for child in node.children:
                child._up = parent
            node._children = ()
            node._up = None
    with np.errstate(over="ignore", invalid="ignore"):
        for node in root.traverse():
            node._dist *= scale
            if not np.isfinite(node.dist):
                raise ToytreeError("inferred edge length exceeds floating-point range.")
    root._dist = 0.0
    tree._update()
    negatives = [n.dist for n in tree if n.up is not None and n.dist < 0]
    if negatives:
        message = (
            f"Inferred {len(negatives)} negative edge lengths "
            f"(minimum {min(negatives):.6g}); estimates are not clipped."
        )
        if negative_edges == "raise":
            raise ToytreeError(message)
        warnings.warn(message, UserWarning, stacklevel=3)
    return tree


def bionj_weight(variance, i, j, keep):
    """Bound Gascuel's variance weight, using equal weights at zero variance."""
    if variance[i, j] == 0:
        return 0.5
    contrast = np.sum(variance[j, keep] - variance[i, keep])
    return float(np.clip(0.5 + contrast / (2 * len(keep) * variance[i, j]), 0, 1))


def joining(data, negative_edges, bionj=False):
    """NJ selection with NJ or BIONJ distance reduction."""
    if negative_edges not in ("allow", "raise"):
        raise ToytreeError("negative_edges must be 'allow' or 'raise'.")
    arr, labels, scale = validate_matrix(data, 3)
    nodes = [Node(name=name) for name in labels]
    variance = arr.copy()
    identifiers = list(range(len(nodes)))
    while len(nodes) > 3:
        n = len(nodes)
        sums = arr.sum(axis=1) / (n - 2)
        q = arr - sums[:, None] - sums[None, :]
        rows, cols = np.triu_indices(n, 1)
        if bionj:
            rows, cols = np.tril_indices(n, -1)
        scores = q[rows, cols]
        # Complementary pairs tie at four clusters; ignore roundoff in Q.
        best = np.flatnonzero(scores <= scores.min() + 32 * np.finfo(float).eps)[0]
        i, j = rows[best], cols[best]
        li = (arr[i, j] + sums[i] - sums[j]) / 2
        lj = arr[i, j] - li
        keep = np.array([k for k in range(n) if k not in (i, j)])
        weight = bionj_weight(variance, i, j, keep) if bionj else 0.5
        distances = weight * (arr[i, keep] - li) + (1 - weight) * (arr[j, keep] - lj)
        variances = (
            weight * variance[i, keep]
            + (1 - weight) * variance[j, keep]
            - weight * (1 - weight) * variance[i, j]
        )
        parent = Node()
        for node, length in ((nodes[i], li), (nodes[j], lj)):
            node._dist = float(length)
            parent._add_child(node)
        nodes = [nodes[k] for k in keep] + [parent]
        merged_id = max(identifiers[i], identifiers[j])
        identifiers = [identifiers[k] for k in keep] + [merged_id]

        def reduce(matrix, values):
            result = np.zeros((n - 1, n - 1))
            result[:-1, :-1] = matrix[np.ix_(keep, keep)]
            result[-1, :-1] = result[:-1, -1] = values
            return result

        arr = reduce(arr, distances)
        variance = reduce(variance, variances)
        if bionj:
            order = np.argsort(identifiers)
            identifiers = [identifiers[k] for k in order]
            nodes = [nodes[k] for k in order]
            arr = arr[np.ix_(order, order)]
            variance = variance[np.ix_(order, order)]
    root = Node()
    for i, node in enumerate(nodes):
        j, k = [x for x in range(3) if x != i]
        node._dist = float((arr[i, j] + arr[i, k] - arr[j, k]) / 2)
        root._add_child(node)
    return finish_tree(root, scale, negative_edges)
