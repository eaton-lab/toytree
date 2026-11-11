"""Shared contracts for distance calculations (no input mutation)."""

import math
from numbers import Real

import numpy as np

from toytree import Node, ToyTree
from toytree.utils import ToytreeError


def validate_tree(tree):
    """Require a ToyTree without imposing between-tree tip-name restrictions."""
    if not isinstance(tree, ToyTree):
        raise ToytreeError("Node distances require a ToyTree object.")


def select_node(tree, query, *, default_root=False):
    """Resolve exactly one endpoint, never silently select a regex match."""
    validate_tree(tree)
    if isinstance(query, (bool, np.bool_)):
        raise ToytreeError(
            "A node query must be an integer index, name, regex, or Node; "
            "not a Boolean."
        )
    if query is None and default_root:
        return tree.treenode
    if query is None:
        raise ToytreeError("A node endpoint is required.")
    if isinstance(query, Node) and not any(query is node for node in tree):
        raise ToytreeError("Selected Node does not belong to this tree.")
    try:
        nodes = tree.get_nodes(query)
    except (IndexError, TypeError, ValueError) as exc:
        raise ToytreeError(f"Invalid node query {query!r}: {exc}") from exc
    if len(nodes) != 1:
        raise ToytreeError(
            f"Node query {query!r} must select exactly one node; matched {len(nodes)}."
        )
    return nodes[0]


def validate_lengths(nodes):
    """Validate only edges used by the requested weighted calculation."""
    for node in nodes:
        value = node.dist
        try:
            valid = (
                isinstance(value, Real)
                and not isinstance(value, (bool, np.bool_))
                and math.isfinite(value)
                and value >= 0
            )
        except (OverflowError, TypeError, ValueError):
            valid = False
        if not valid:
            raise ToytreeError(
                f"Edge at node {node.idx} must have a finite, nonnegative length."
            )


def checked_distance_sum(values):
    """Accurately sum validated lengths, reporting overflow as a domain error."""
    try:
        result = math.fsum(values)
    except OverflowError as exc:
        raise ToytreeError(
            "Distance overflow; rescale branch lengths to smaller values."
        ) from exc
    if not math.isfinite(result):
        raise ToytreeError(
            "Distance overflow; rescale branch lengths to smaller values."
        )
    return result


def checked_distance_add(left, right):
    """Add validated distances, scalars or arrays, without leaking warnings."""
    if not isinstance(left, np.ndarray) and not isinstance(right, np.ndarray):
        result = float(left) + float(right)
        if not math.isfinite(result):
            raise ToytreeError(
                "Distance overflow; rescale branch lengths to smaller values."
            )
        return result
    with np.errstate(over="ignore", invalid="ignore"):
        result = np.add(left, right)
    if not np.all(np.isfinite(result)):
        raise ToytreeError(
            "Distance overflow; rescale branch lengths to smaller values."
        )
    return result


def validate_pair(tree1, tree2):
    """Require uniquely identified, identical tip sets."""
    for tree in (tree1, tree2):
        if not isinstance(tree, ToyTree):
            raise ToytreeError("Tree comparisons require two ToyTree objects.")
        labels = tree.get_tip_labels()
        if any(not isinstance(i, str) or not i.strip() for i in labels):
            raise ToytreeError("Tree comparisons require nonempty tip names.")
        if len(set(labels)) != len(labels):
            raise ToytreeError("Tree comparisons require unique tip names.")
    if set(tree1.get_tip_labels()) != set(tree2.get_tip_labels()):
        raise ToytreeError(
            "Tree comparisons require identical tip sets; prune explicitly if needed."
        )


def split_edges(tree):
    """Yield canonical tip splits with owning nodes, including basal duplicates."""
    all_tips = frozenset(tree.get_tip_labels())
    below = {}
    for node in tree:
        below[node] = (
            frozenset([node.name])
            if node.is_leaf()
            else frozenset().union(*(below[c] for c in node.children))
        )
        if node.is_root():
            continue
        other = all_tips - below[node]
        if below[node] and other:
            sides = sorted((tuple(sorted(below[node])), tuple(sorted(other))))
            yield node, tuple(sides)


def internal_splits(tree):
    """Return unique nontrivial splits, independent of root and unary representation."""
    return sorted({split for _, split in split_edges(tree) if min(map(len, split)) > 1})


def validate_boolean(value, name):
    """Reject truthiness coercion for scientific calculation switches."""
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a Boolean.")
