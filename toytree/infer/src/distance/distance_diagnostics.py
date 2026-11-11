"""Descriptive comparison of observed distances and signed tree paths."""

import numpy as np
import pandas as pd

from toytree import ToyTree
from toytree.infer.src.distance._distance_inference import validate_matrix
from toytree.utils import ToytreeError

__all__ = ["distance_tree_diagnostics"]


def distance_tree_diagnostics(tree: ToyTree, data: np.ndarray | pd.DataFrame) -> dict:
    """Return matrices and fit statistics, excluding the root stem.

    The dictionary contains observed, fitted, residuals (fitted-observed),
    n_taxa, n_pairs, rmse, mae, max_abs_error, negative_edge_count, and
    min_edge_length. Matrices are DataFrames in input order; scalar errors
    count each unordered tip pair once. Signed edge lengths are supported.
    These summaries are not confidence estimates or model-selection scores.
    """
    if not isinstance(tree, ToyTree):
        raise ToytreeError("tree must be a ToyTree.")
    arr, labels, scale = validate_matrix(data, 2)
    names = tree.get_tip_labels()
    if len(set(names)) != len(names) or set(names) != set(labels):
        raise ToytreeError("tree tips must uniquely match distance matrix labels.")
    edges = [n.dist for n in tree if n.up is not None]
    if not np.isfinite(edges).all():
        raise ToytreeError("tree edges must be finite.")
    fitted = np.zeros_like(arr)
    positions = {name: i for i, name in enumerate(labels)}
    descendants = {}
    for node in tree:
        if node.is_leaf():
            descendants[node.idx] = (np.array([positions[node.name]]), np.zeros(1))
            continue
        indices, lengths = [], []
        for child in node.children:
            ci, cd = descendants.pop(child.idx)
            cd = cd + child.dist
            # Batch prior child groups at polytomies rather than issuing one
            # tiny matrix assignment for every pair of children.
            prior = zip(indices, lengths)
            if len(indices) > 1:
                prior = [(np.concatenate(indices), np.concatenate(lengths))]
            for pi, pdist in prior:
                block = pdist[:, None] + cd[None, :]
                fitted[np.ix_(pi, ci)] = block
                fitted[np.ix_(ci, pi)] = block.T
            indices.append(ci)
            lengths.append(cd)
        descendants[node.idx] = (np.concatenate(indices), np.concatenate(lengths))
    observed = arr * scale
    residuals = fitted - observed
    if not np.isfinite(residuals).all():
        raise ToytreeError("tree path or residual exceeds floating-point range.")
    values = np.abs(residuals[np.triu_indices(len(labels), 1)])
    largest = float(values.max())
    result = {
        key: pd.DataFrame(value, index=labels, columns=labels)
        for key, value in (
            ("observed", observed),
            ("fitted", fitted),
            ("residuals", residuals),
        )
    }
    result.update(
        n_taxa=len(labels),
        n_pairs=len(values),
        rmse=largest * float(np.sqrt(np.mean((values / largest) ** 2)))
        if largest
        else 0.0,
        mae=largest * float(np.mean(values / largest)) if largest else 0.0,
        max_abs_error=largest,
        negative_edge_count=sum(x < 0 for x in edges),
        min_edge_length=min(edges),
    )
    return result
