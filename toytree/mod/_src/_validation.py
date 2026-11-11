"""Validation and atomic edits shared by tree modification methods."""

from functools import wraps
from inspect import signature

import numpy as np

from toytree.core import Node
from toytree.utils import ToytreeError


def finite_nonnegative(value, name, *, positive=False):
    """Validate a scalar distance or rate parameter before mutation."""
    if isinstance(value, (bool, np.bool_)) or not np.isscalar(value):
        raise ToytreeError(f"{name} must be a finite number.")
    try:
        value = float(value)
    except (TypeError, ValueError) as exc:
        raise ToytreeError(f"{name} must be a finite number.") from exc
    if not np.isfinite(value) or value < 0 or (positive and value == 0):
        limit = "positive" if positive else "non-negative"
        raise ToytreeError(f"{name} must be finite and {limit}.")
    return value


def valid_lengths(tree):
    """Reject unsupported distances before transforming a tree."""
    values = np.array([n.dist for n in tree])
    if not np.isfinite(values).all() or (values < 0).any():
        raise ToytreeError("Tree branch lengths must be finite and non-negative.")


def atomic_edit(func=None, *, refresh=True):
    """Commit a potentially multi-step edit only after it succeeds.

    Node selectors refer to the input tree and are remapped to its work copy.
    Donor subtrees remain separate inputs. Successful in-place edits retain
    the ToyTree object; callers must refresh previously held Node objects.
    Use refresh=False only for operations that already refresh and validate
    their result on every path that changes structural or distance data.
    """
    if func is None:
        return lambda wrapped: atomic_edit(wrapped, refresh=refresh)
    sig = signature(func)

    @wraps(func)
    def wrapped(tree, *args, **kwargs):
        bound = sig.bind(tree, *args, **kwargs)
        if not bound.arguments.get("inplace", False):
            return func(tree, *args, **kwargs)
        work = tree.copy()

        def remap(value):
            if isinstance(value, Node):
                if value not in set(tree):
                    raise ToytreeError("Node selector does not belong to this tree.")
                return work[value.idx]
            if isinstance(value, tuple):
                return tuple(remap(i) for i in value)
            if isinstance(value, list):
                return [remap(i) for i in value]
            return value

        bound.arguments["tree"] = work
        for key in ("query", "splits", "edge"):
            if key in bound.arguments:
                bound.arguments[key] = remap(bound.arguments[key])
        result = func(*bound.args, **bound.kwargs)
        # Refresh on the work tree so even a late failure cannot alter the caller.
        if refresh:
            result._update()
        commit_tree(tree, result)
        return tree

    return wrapped


def commit_tree(tree, result):
    """Install a validated work tree and its ready caches without a fallible refresh."""
    tree.__dict__.update(prepare_tree_state(result))


def prepare_tree_state(result):
    """Build commit state before changing any member of a collection."""
    return dict(
        treenode=result.treenode,
        _feature_metadata=result.feature_metadata,
        _idx_dict=dict(result._idx_dict),
        nnodes=result.nnodes,
        ntips=result.ntips,
    )
