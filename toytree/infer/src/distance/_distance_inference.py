"""Shared validation and tree construction for distance inference."""

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd

from toytree import Node, ToyTree
from toytree.utils import ToytreeError
from toytree.utils.src.labels import validate_labels


@dataclass(frozen=True)
class ValidatedDistances:
    """Private validated snapshot shared between stages of one workflow."""

    values: np.ndarray
    labels: list
    scale: float


def validate_matrix(data, minimum=1):
    """Copy a real matrix; tolerate relative symmetry noise of 1e-10.

    Diagonal and absolute symmetry tolerance is 1e-12 after scaling by
    the largest distance. Accepted noise is zeroed / symmetrized.
    """
    if isinstance(data, ValidatedDistances):
        if len(data.labels) < minimum:
            raise ToytreeError(f"distance matrix requires at least {minimum} taxa.")
        return data.values.copy(), list(data.labels), data.scale
    try:
        raw = np.asarray(data)
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "distance matrix must be a rectangular numeric array."
        ) from exc
    if np.iscomplexobj(raw):
        raise ToytreeError("distance matrix must be real.")
    try:
        # Copy the ndarray, not the original object's __array__ result: some
        # pandas/NumPy combinations do not honor copy=True on a DataFrame.
        # Normalization below must own writable storage and preserve the input.
        arr = np.array(raw, dtype=float, copy=True)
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


def _minimum_pair(arr, active, sums=None, lower=False):
    """Select the first logical triangular score within the existing tie tolerance.

    Two bounded passes avoid allocating a dense Q and triangular indices.
    Row reductions retain logical active-column order.
    """
    n = len(active)
    columns = np.arange(n)
    minimum = np.inf
    best_pair = None
    small = None
    block_size = 128
    for start in range(0, n, block_size):
        stop = min(start + block_size, n)
        block = arr[np.ix_(active[start:stop], active)]
        if sums is not None:
            block -= sums[start:stop, None]
            block -= sums[None, :]
        rows = np.arange(start, stop)[:, None]
        block[(columns >= rows) if lower else (columns <= rows)] = np.inf
        if sums is None:
            index = int(block.argmin())
            value = float(block.flat[index])
            if value < minimum:
                minimum = value
                row, col = divmod(index, n)
                best_pair = (start + row, col)
        else:
            minimum = min(minimum, float(block.min()))
            if n <= block_size:
                small = block
    if sums is None:
        return best_pair
    if small is not None:
        index = int(np.flatnonzero(small <= minimum + 32 * np.finfo(float).eps)[0])
        return divmod(index, n)
    threshold = minimum + (32 * np.finfo(float).eps if sums is not None else 0)
    for start in range(0, n, block_size):
        stop = min(start + block_size, n)
        block = arr[np.ix_(active[start:stop], active)]
        if sums is not None:
            block -= sums[start:stop, None]
            block -= sums[None, :]
        rows = np.arange(start, stop)[:, None]
        eligible = (columns < rows) if lower else (columns > rows)
        hits = np.flatnonzero(eligible & (block <= threshold))
        if len(hits):
            row, col = divmod(int(hits[0]), n)
            return start + row, col
    raise ToytreeError("No finite joining pair.")


def joining(data, negative_edges, bionj=False):
    """Validate inputs before joining with reusable matrix storage."""
    if negative_edges not in ("allow", "raise"):
        raise ToytreeError("negative_edges must be 'allow' or 'raise'.")
    return _joining_validated(*validate_matrix(data, 3), negative_edges, bionj)


def _joining_validated(arr, labels, scale, negative_edges="allow", bionj=False):
    """Consume an owned scaled matrix, preserving logical active ordering."""
    nodes = [Node(name=name) for name in labels]
    variance = arr.copy() if bionj else None
    active = np.arange(len(nodes))
    identifiers = list(range(len(nodes)))
    while len(nodes) > 3:
        n = len(nodes)
        sums = np.empty(n)
        for start in range(0, n, 128):
            stop = min(start + 128, n)
            sums[start:stop] = arr[np.ix_(active[start:stop], active)].sum(axis=1) / (
                n - 2
            )
        i, j = _minimum_pair(arr, active, sums, lower=bionj)
        si, sj = active[i], active[j]
        li = (arr[si, sj] + sums[i] - sums[j]) / 2
        lj = arr[si, sj] - li
        keep = np.array([k for k in range(n) if k not in (i, j)])
        slots = active[keep]
        weight = bionj_weight(variance, si, sj, slots) if bionj else 0.5
        distances = weight * (arr[si, slots] - li) + (1 - weight) * (
            arr[sj, slots] - lj
        )
        if bionj:
            variances = (
                weight * variance[si, slots]
                + (1 - weight) * variance[sj, slots]
                - weight * (1 - weight) * variance[si, sj]
            )
            variance[si, slots] = variance[slots, si] = variances
            variance[si, si] = 0
        arr[si, slots] = arr[slots, si] = distances
        arr[si, si] = 0
        parent = Node()
        for node, length in ((nodes[i], li), (nodes[j], lj)):
            node._dist = float(length)
            parent._add_child(node)
        nodes = [nodes[k] for k in keep] + [parent]
        merged_id = max(identifiers[i], identifiers[j])
        identifiers = [identifiers[k] for k in keep] + [merged_id]
        active = np.r_[slots, si]
        if bionj:
            order = np.argsort(identifiers)
            identifiers = [identifiers[k] for k in order]
            nodes = [nodes[k] for k in order]
            active = active[order]
    root = Node()
    for i, node in enumerate(nodes):
        j, k = [x for x in range(3) if x != i]
        a, b, c = active[i], active[j], active[k]
        node._dist = float((arr[a, b] + arr[a, c] - arr[b, c]) / 2)
        root._add_child(node)
    return finish_tree(root, scale, negative_edges)
