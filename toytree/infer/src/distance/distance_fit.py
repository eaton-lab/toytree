"""Least-squares branch-length fitting on a fixed topology."""

import warnings

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr

from toytree import ToyTree
from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src.distance._distance_inference import validate_matrix
from toytree.infer.src.distance.distance_diagnostics import distance_tree_diagnostics
from toytree.utils import ToytreeError

__all__ = ["fit_distance_tree"]


def _path_design(tree, labels):
    """Group indistinguishable edges and build unordered-pair incidence."""
    groups, unfitted = edge_groups(tree, labels)
    pairs = np.triu_indices(len(labels), 1)
    rows, cols = [], []
    for col, (mask, _) in enumerate(groups):
        side = np.array([bool(mask & (1 << i)) for i in range(len(labels))])
        selected = np.flatnonzero(side[pairs[0]] != side[pairs[1]])
        rows.append(selected)
        cols.append(np.full(len(selected), col))
    ridx, cidx = np.concatenate(rows), np.concatenate(cols)
    design = csr_matrix(
        (np.ones(len(ridx)), (ridx, cidx)), shape=(len(pairs[0]), len(groups))
    )
    return design, groups, unfitted, pairs


def _solve(design, observed, nonnegative):
    """Solve on scaled distances and independently check optimality."""
    limit = max(100, 10 * design.shape[1])
    raw = lsmr(design, observed, atol=1e-13, btol=1e-13, maxiter=limit)
    x, status, iterations = raw[0], int(raw[1]), int(raw[2])
    if status not in (0, 1, 2, 4, 5):
        raise ToytreeError(
            f"Ordinary least-squares solver did not converge (status {status})."
        )
    solver = "lsmr"
    if nonnegative and np.any(x < 0):
        fit = lsq_linear(
            design,
            observed,
            bounds=(0, np.inf),
            method="trf",
            tol=1e-12,
            lsmr_tol=1e-14,
            max_iter=1000,
            lsmr_maxiter=limit,
        )
        if not fit.success:
            raise ToytreeError(
                f"Nonnegative least-squares solver failed: {fit.message}"
            )
        x, status, iterations = fit.x, int(fit.status), int(fit.nit)
        solver = "lsq_linear"
    residual = design @ x - observed
    gradient = np.asarray(design.T @ residual) / design.shape[0]
    if nonnegative:
        violation = max(
            float(np.max(np.maximum(-gradient, 0))),
            float(np.max(np.abs(x * gradient))),
            float(np.max(np.maximum(-x, 0))),
        )
    else:
        violation = float(np.max(np.abs(gradient)))
    if not np.isfinite(x).all() or not np.isfinite(violation) or violation > 1e-9:
        raise ToytreeError(
            "Branch-length fitting failed the independent optimality check."
        )
    return x, dict(
        success=True,
        solver=solver,
        status=status,
        iterations=iterations,
        optimality_violation=violation,
        optimality_tolerance=1e-9,
        design_shape=design.shape,
        design_nnz=design.nnz,
    )


def fit_distance_tree(tree, data, *, nonnegative=True, full=False):
    """Fit unweighted least-squares lengths without changing topology.

    Minimize squared path residuals over each unordered tip pair once.
    Distances must meet the same requirements as NJ/BIONJ, with at least
    two taxa and an exact unique tip-label match. Return a copied ToyTree.
    nonnegative=True constrains fitted split lengths to be nonnegative;
    False permits negative estimates and warns once when any result edge
    is negative. No estimates are silently clipped or edges contracted.

    Degree-two roots and unary chains can give multiple edges the same
    observable split. Fit their total and distribute it in proportion to
    existing nonnegative lengths, or equally if all are zero or any are
    negative. Root stems and edges traversed by no tip pair remain unchanged.
    Distances cannot identify their lengths or the position of a drawing root.
    All input lengths must be finite, including preserved unfitted edges.

    full=True returns tree, diagnostics (distance_tree_diagnostics), solver
    information, and an edges DataFrame indexed by child-node index. Its
    columns group, fitted, original_length, fitted_length, allocation, and
    group_length describe allocation of fitted totals; unfitted rows have
    missing group/allocation/group_length. The solver reports normalized
    KKT/stationarity violation on scaled distances, iterations, status,
    design_shape and design_nnz. Fits that fail convergence or this check
    raise ToytreeError. This is not topology inference or uncertainty estimation.
    """
    if not isinstance(tree, ToyTree):
        raise ToytreeError("tree must be a ToyTree.")
    for name, flag in [("nonnegative", nonnegative), ("full", full)]:
        if not isinstance(flag, (bool, np.bool_)):
            raise ToytreeError(f"{name} must be a boolean.")
    arr, labels, scale = validate_matrix(data, 2)
    names = tree.get_tip_labels()
    if len(names) != len(set(names)) or set(names) != set(labels):
        raise ToytreeError("tree tips must uniquely match distance matrix labels.")
    if not np.isfinite([n.dist for n in tree]).all():
        raise ToytreeError(
            "Input tree lengths must be finite, including the root stem."
        )
    design, groups, unfitted, pairs = _path_design(tree, labels)
    values, solver = _solve(design, arr[pairs], nonnegative)
    with np.errstate(over="ignore", invalid="ignore"):
        totals = values * scale
    if not np.isfinite(totals).all():
        raise ToytreeError("Fitted lengths exceed floating-point range.")
    # Retain the path-overflow check even when no diagnostic tables are requested.
    if not full:
        with np.errstate(over="ignore", invalid="ignore"):
            residuals = design @ totals - arr[pairs] * scale
        if not np.isfinite(residuals).all():
            raise ToytreeError("tree path or residual exceeds floating-point range.")
    result = tree.copy()
    records = []
    for group, ((_, indices), total) in enumerate(zip(groups, totals)):
        original = np.array([tree[i].dist for i in indices])
        if (original < 0).any() or not original.any():
            shares = np.full(len(indices), 1 / len(indices))
        else:
            shares = original / original.max()
            shares /= shares.sum()
        for idx, share in zip(indices, shares):
            result[idx]._dist = float(total * share)
            if full:
                records.append(
                    dict(
                        node_idx=idx,
                        group=group,
                        fitted=True,
                        original_length=tree[idx].dist,
                        fitted_length=result[idx].dist,
                        allocation=share,
                        group_length=total,
                    )
                )
    for idx in unfitted if full else []:
        records.append(
            dict(
                node_idx=idx,
                group=None,
                fitted=False,
                original_length=tree[idx].dist,
                fitted_length=tree[idx].dist,
                allocation=np.nan,
                group_length=np.nan,
            )
        )
    result._update()
    if not full:
        if not nonnegative and any(n.dist < 0 for n in result[:-1]):
            warnings.warn(
                "Least-squares result contains negative edge lengths; "
                "estimates are not clipped.",
                UserWarning,
                stacklevel=2,
            )
        return result
    diagnostics = distance_tree_diagnostics(result, data)
    if not nonnegative and diagnostics["negative_edge_count"]:
        warnings.warn(
            "Least-squares result contains negative edge lengths; "
            "estimates are not clipped.",
            UserWarning,
            stacklevel=2,
        )
    table = pd.DataFrame(records).set_index("node_idx").sort_index()
    table["group"] = table["group"].astype("Int64")
    output = dict(tree=result, diagnostics=diagnostics, solver=solver, edges=table)
    return output if full else result
