"""Explicit identity alignment and numerical validation for inference."""

from numbers import Integral

import numpy as np
import pandas as pd

from toytree.core import Node
from toytree.pcm.src.sim._utils import validate_tree_for_simulation
from toytree.utils import ToytreeError


def validate_tree(tree):
    """Validate actual edges before any rescaling or epsilon approximation."""
    return validate_tree_for_simulation(tree)


def node_indices(tree, index):
    """Resolve exact node names, indices or Nodes, rejecting collisions."""
    if not index.is_unique:
        raise ToytreeError("data index must be unique; duplicate identities found.")
    names = {}
    for node in tree:
        names.setdefault(node.name, []).append(node.idx)
    indices = []
    for key in index:
        if isinstance(key, Node):
            matches = [key.idx] if any(key is node for node in tree) else []
        elif isinstance(key, Integral) and not isinstance(key, (bool, np.bool_)):
            matches = [int(key)] if 0 <= key < tree.nnodes else []
        elif isinstance(key, str):
            matches = names.get(key, [])
        else:
            matches = []
        if len(matches) != 1:
            raise ToytreeError(f"Unknown or ambiguous node identity: {key!r}.")
        indices.append(matches[0])
    if len(set(indices)) != len(indices):
        raise ToytreeError("Multiple data identities refer to the same node.")
    return indices


def align_series(tree, data, *, numeric=False, complete=False):
    """Return all-node Series aligned by identity; never discard missing keys."""
    if isinstance(data, str):
        data = tree.get_node_data(data, missing=np.nan)
    if not isinstance(data, pd.Series):
        raise ToytreeError("data must be a feature name (str) or pandas Series.")
    out = data.copy() if numeric else data.astype(object)
    out.index = node_indices(tree, out.index)
    out = out.reindex(range(tree.nnodes))
    if numeric:
        try:
            out = out.astype(float)
        except (ValueError, TypeError) as exc:
            raise ToytreeError("continuous trait values must be numeric.") from exc
        if np.isinf(out.to_numpy()).any():
            raise ToytreeError("trait values must be finite.")
    if complete and out.iloc[: tree.ntips].isna().any():
        raise ToytreeError("tip trait values cannot be missing for model fitting.")
    return out


def tip_values(tree, data, *, name="data", nonnegative=False):
    """Align labeled single traits, or accept positional arrays of tip length."""
    if isinstance(data, pd.DataFrame) and data.shape[1] == 1:
        data = data.iloc[:, 0]
    if isinstance(data, (str, pd.Series)):
        arr = (
            align_series(tree, data, numeric=True, complete=True)
            .iloc[: tree.ntips]
            .to_numpy()
        )
    else:
        try:
            arr = np.asarray(data, dtype=float)
        except (ValueError, TypeError) as exc:
            raise ToytreeError(f"{name} must contain numeric values.") from exc
    if arr.shape != (tree.ntips,) or not np.isfinite(arr).all():
        raise ToytreeError(f"{name} must contain one finite value per tip.")
    if nonnegative and (arr < 0).any():
        raise ToytreeError(f"{name} must be non-negative standard errors.")
    return arr


def tip_dataframe(tree, data):
    """Align regression rows before Patsy's documented missing-row filtering."""
    labels = tree.get_tip_labels()
    if len(set(labels)) != len(labels):
        raise ToytreeError("Regression requires unique tree tip names.")
    if data is None:
        return tree.get_tip_data().set_index("name")
    if not isinstance(data, pd.DataFrame):
        raise ToytreeError("data must be a pandas DataFrame or None.")
    if not data.columns.is_unique:
        raise ToytreeError("data columns must be unique.")
    frame = data.copy()
    try:
        frame.index = node_indices(tree, frame.index)
    except ToytreeError as exc:
        raise ToytreeError(f"Could not align data rows to tree tips: {exc}") from exc
    if not set(range(tree.ntips)).issubset(frame.index):
        raise ToytreeError("Could not align data rows to all tree tips.")
    frame = frame.loc[range(tree.ntips)].copy()
    frame.index = labels
    return frame


def positive_float(value, name):
    """Validate a positive finite numerical control."""
    from toytree.pcm.src.sim._utils import validate_finite_float

    value = validate_finite_float(value, name)
    if value <= 0:
        raise ToytreeError(f"{name} must be positive and finite.")
    return value


def validate_bounds(bounds, name, *, nonnegative=False):
    """Validate a finite ordered pair of optimization bounds."""
    try:
        arr = np.asarray(bounds, dtype=float)
    except (ValueError, TypeError) as exc:
        raise ToytreeError(f"{name} must be finite ordered bounds.") from exc
    if arr.shape != (2,) or not np.isfinite(arr).all() or arr[0] >= arr[1]:
        raise ToytreeError(f"{name} must be finite bounds with lower < upper.")
    if nonnegative and arr[0] < 0:
        raise ToytreeError(f"{name} lower bound must be non-negative.")
    return tuple(arr)


def validate_design(X, y):
    """Reject nonfinite, rank-deficient or saturated regression designs."""
    if not np.isfinite(X).all() or not np.isfinite(y).all():
        raise ToytreeError("Response and design matrix must be finite.")
    if X.shape[1] == 0 or X.shape[0] <= X.shape[1]:
        raise ToytreeError("Design requires more observations than coefficients.")
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ToytreeError(
            "Design matrix is rank deficient; remove redundant predictors."
        )


def cholesky(matrix):
    """Factor the stated covariance without silently changing its model."""
    if not np.isfinite(matrix).all():
        raise ToytreeError(
            "Covariance contains non-finite values; check parameter bounds and units."
        )
    try:
        return np.linalg.cholesky(matrix)
    except np.linalg.LinAlgError as exc:
        raise ToytreeError(
            "Singular or non-positive-definite covariance; check zero-length "
            "paths and redundant observations, or specify observation error "
            "in a model that supports it. No diagonal jitter was added."
        ) from exc
