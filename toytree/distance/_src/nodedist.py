#!/usr/bin/env python

"""Node distance functions.

Endpoints are selected by unique names, indices, or Nodes in the tree.
Weighted calculations require finite nonnegative lengths on traversed edges.
Root stems are outside paths between existing nodes.
"""

from typing import Dict, Iterator, Tuple, TypeVar, Union

import numpy as np
import pandas as pd

from toytree import Node, ToyTree
from toytree.core.apis import TreeDistanceAPI, add_subpackage_method
from toytree.utils import ToytreeError

from ._validation import (
    checked_distance_add,
    checked_distance_sum,
    select_node,
    validate_boolean,
    validate_lengths,
    validate_tree,
)

# type aliases
Query = TypeVar("Query", str, int, Node, None)

# put functions here to have then exposed to 'distance' subpackage API
__all__ = [
    "get_node_path",
    "iter_node_path",
    "get_node_distance",
    "get_node_distance_matrix",
    "get_internal_node_distance_matrix",
    "get_tip_distance_matrix",
    "get_descendant_dists",
    "iter_descendant_dists",
    "get_farthest_node",
    "get_farthest_node_distance",
]


@add_subpackage_method(TreeDistanceAPI)
def get_node_path(tree: ToyTree, node0: Query, node1: Query) -> Tuple[Node]:
    """Return a tuple of Nodes connecting two Nodes (including at ends).

    Parameters
    ----------
    tree: ToyTree
        A tree containing the queried Nodes.
    node0: int, str, or Node
        A Node in the tree at the start of the path. Nodes can be
        queried by int idx label, str name, or as Node objects.
    node1: int, str, or Node
        A Node in the tree at the end of the path.

    Example
    -------
    >>> tree = toytree.rtree.imbtree(10)
    >>> tree.distance.get_node_path(0, 2)
    >>> # (<Node(idx=0)>, <Node(idx=10)>, <Node(idx=11)>, <Node(idx=2)>)
    """
    return tuple(iter_node_path(tree, node0, node1))


@add_subpackage_method(TreeDistanceAPI)
def iter_node_path(tree: ToyTree, node0: Query, node1: Query) -> Iterator[Node]:
    """Yield the path between two Nodes, including both endpoints.

    Both selectors are validated on first iteration, before yielding any
    Node. Lengths are not inspected. Names/regex must select one owned node;
    integer indices (including negative indices) are allowed, Booleans are not.
    """
    n0 = select_node(tree, node0)
    n1 = select_node(tree, node1)
    mrca = tree.get_mrca_node(n0, n1)

    # yield start of path
    if n0 != mrca:
        yield n0

    # yield from start -> mrca
    for node in n0.iter_ancestors(root=mrca):
        yield node

    # yield mrca
    yield mrca

    # yield path from mrca -> end
    for node in list(n1.iter_ancestors(root=mrca))[::-1]:
        yield node

    # yield end
    if n1 != mrca:
        yield n1


# >3X faster than older TreeNode.get_distance(), and scales better.
# If the tree is ultrametric we could calculate 2X faster by just
# doubling the distance to mrca...
@add_subpackage_method(TreeDistanceAPI)
def get_node_distance(
    tree: ToyTree,
    node0: Query,
    node1: Query,
    topology_only: bool = False,
) -> float:
    """Return patristic distance between two Nodes on a ToyTree.

    Parameters
    ----------
    tree: toytree.ToyTree
        A ToyTree instance.
    node0: int, str, or Node
        A Node in the tree.
    node1: int, str, or Node
        Another Node in the tree.
    topology_only: bool
        If True then distance is measured as number of edges between
        the two Nodes.

    Returns
    -------
    distance: float or int
        The patristic distance between two nodes (the minimum
        distance along edges connecting them that passes through
        their common ancestor). Weighted distances are floats and
        topology-only distances are integer edge counts. Only connecting
        edges are validated; self-distances are zero and root stems are
        excluded. Overflow raises ToytreeError; rescale branch lengths.

    Example
    -------
    >>> tree = toytree.rtree.unittree(10, seed=123)
    >>> toytree.distance.get_node_distance(tree, 0, 1)
    """
    validate_boolean(topology_only, "topology_only")
    node0 = select_node(tree, node0)
    node1 = select_node(tree, node1)
    if node0 is node1:
        return 0 if topology_only else 0.0
    mrca = tree.get_mrca_node(node0, node1)
    edges = []
    for node in (node0, node1):
        if node is not mrca:
            edges.extend([node, *node.iter_ancestors(mrca)])
    if topology_only:
        return len(edges)
    validate_lengths(edges)
    return checked_distance_sum(node.dist for node in edges)


@add_subpackage_method(TreeDistanceAPI)
def get_node_distance_matrix(
    tree: ToyTree,
    topology_only: bool = False,
    df: bool = False,
    *,
    labels: str = None,
) -> Union[np.ndarray, pd.DataFrame]:
    """Return pairwise distances between all Nodes in a ToyTree.

    Parameters
    ----------
    tree: toytree.ToyTree
        A ToyTree.
    topology_only: bool
        If True distances represent the number of edges between Nodes.
    df: bool
        If True a pandas.DataFrame is returned instead of np.ndarray.
    labels: None or "idx"
        DataFrame labels: None retains tip names and string internal
        indices; "idx" uses unique integer node indices. Requires df=True.
        Duplicate names remain allowed with the default labels.

    Notes
    -----
    Only edges connecting requested nodes require finite, nonnegative
    lengths. Root stems are excluded. Overflow raises ToytreeError; rescale
    branch lengths if necessary. Topology-only mode ignores lengths.
    The requested k-by-k block is computed without a full all-node matrix;
    storage is O(n + k**2) and work O(n*k + k**2).

    Returns
    -------
    node_distance_matrix: np.ndarray or pd.DataFrame
        A matrix is returned as a np.ndarray with rows and columns
        ordered by Node int idx labels, or as a pd.DataFrame with
        row and column names as str Node names for leaf Nodes and idx
        labels for internal Nodes.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10, seed=123)
    >>> toytree.distance.get_node_distance_matrix(tree)
    """
    _validate_matrix_args(tree, topology_only, df, labels)
    return _distance_matrix(tree, list(tree), topology_only, df, labels)


@add_subpackage_method(TreeDistanceAPI)
def get_internal_node_distance_matrix(
    tree: ToyTree,
    topology_only: bool = False,
    df: bool = False,
    *,
    labels: str = None,
) -> Union[np.ndarray, pd.DataFrame]:
    """Return pairwise distances between non-leaf Nodes in a ToyTree.

    Parameters
    ----------
    tree: toytree.ToyTree
        A ToyTree.
    topology_only: bool
        If True distances represent the number of edges between Nodes.
    df: bool
        If True a pandas.DataFrame is returned instead of np.ndarray.
    labels: None or "idx"
        DataFrame labels: None retains tip names and string internal
        indices; "idx" uses unique integer node indices. Requires df=True.
        Duplicate names remain allowed with the default labels.

    Notes
    -----
    Only edges connecting requested nodes require finite, nonnegative
    lengths. Root stems are excluded. Overflow raises ToytreeError; rescale
    branch lengths if necessary. Topology-only mode ignores lengths.
    The requested k-by-k block is computed without a full all-node matrix;
    storage is O(n + k**2) and work O(n*k + k**2).

    Returns
    -------
    node_distance_matrix: np.ndarray or pd.DataFrame
        A matrix is returned as a np.ndarray with rows and columns
        ordered by Node int idx labels, or as a pd.DataFrame.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10, seed=123)
    >>> toytree.distance.get_internal_node_distance_matrix(tree)
    """
    _validate_matrix_args(tree, topology_only, df, labels)
    return _distance_matrix(tree, list(tree[tree.ntips :]), topology_only, df, labels)


@add_subpackage_method(TreeDistanceAPI)
def get_tip_distance_matrix(
    tree: ToyTree,
    topology_only: bool = False,
    df: bool = False,
    *,
    labels: str = None,
) -> Union[np.ndarray, pd.DataFrame]:
    """Return pairwise distances between tip Nodes in a ToyTree.

    Parameters
    ----------
    tree: toytree.ToyTree
        The input ToyTree instance.
    topology_only: bool
        If True return edge counts, ignoring stored lengths without editing them.
    df: bool
        If True a pandas.DataFrame is returned instead of np.array
        with str Node names as index and column names.
    labels: None or "idx"
        DataFrame labels: None retains tip names and string internal
        indices; "idx" uses unique integer node indices. Requires df=True.
        Duplicate names remain allowed with the default labels.

    Notes
    -----
    Only edges connecting requested nodes require finite, nonnegative
    lengths. Root stems are excluded. Overflow raises ToytreeError; rescale
    branch lengths if necessary. Topology-only mode ignores lengths.
    The requested k-by-k block is computed without a full all-node matrix;
    storage is O(n + k**2) and work O(n*k + k**2).

    Returns
    -------
    node_distance_matrix: np.ndarray or pd.DataFrame
        A matrix is returned as a np.ndarray with rows and columns
        ordered by Node int idx labels, or as a pd.DataFrame with
        row and column names as str Node names.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10, seed=123)
    >>> toytree.distance.get_tip_distance_matrix(tree)
    """
    _validate_matrix_args(tree, topology_only, df, labels)
    return _distance_matrix(tree, list(tree[: tree.ntips]), topology_only, df, labels)


def _validate_matrix_args(tree, topology_only, df, labels):
    validate_tree(tree)
    validate_boolean(topology_only, "topology_only")
    validate_boolean(df, "df")
    if labels is not None:
        if not isinstance(labels, str) or labels != "idx":
            raise ToytreeError('labels must be None or "idx".')
        if not df:
            raise ToytreeError("labels requires df=True.")


def _distance_matrix(tree, selected, topology_only, df, labels):
    """Fill only requested pairs using distances to their shared ancestor.

    Each frontier holds selected descendants and distances to its node.
    Consume frontiers in postorder, filling cross-child pairs once. Stop at
    the MRCA of all selected nodes: lengths above it are not in any path.
    Storage is O(n + k**2), and work O(n*k + k**2), for k selected nodes.
    No subtraction of root depths or all-node intermediate is needed.
    """
    size = len(selected)
    dtype = int if topology_only else float
    arr = np.zeros((size, size), dtype=dtype)
    positions = {node: idx for idx, node in enumerate(selected)}
    if size > 1:
        frontiers = {}
        for node in tree.traverse("postorder"):
            groups = []
            if node in positions:
                groups.append((np.array([positions[node]]), np.zeros(1, dtype=dtype)))
            for child in node.children:
                indices, distances = frontiers.pop(child)
                if not indices.size:
                    continue
                if topology_only:
                    distances = distances + 1
                else:
                    validate_lengths([child])
                    distances = checked_distance_add(distances, child.dist)
                groups.append((indices, distances))
            if len(groups) == 1:
                indices, distances = groups[0]
            elif groups:
                indices = np.concatenate([g[0] for g in groups])
                distances = np.concatenate([g[1] for g in groups])
            else:
                indices, distances = np.empty(0, dtype=int), np.empty(0, dtype=dtype)
            offset = 0
            for idx0, dist0 in groups[:-1]:
                offset += idx0.size
                idx1, dist1 = indices[offset:], distances[offset:]
                block = (
                    dist0[:, None] + dist1[None, :]
                    if topology_only
                    else checked_distance_add(dist0[:, None], dist1[None, :])
                )
                arr[np.ix_(idx0, idx1)] = block
                arr[np.ix_(idx1, idx0)] = block.T
            if indices.size == size:
                break
            frontiers[node] = indices, distances
    if not df:
        return arr
    index = (
        pd.Index([node.idx for node in selected], dtype=int)
        if labels == "idx"
        else [node.name if node.is_leaf() else str(node.idx) for node in selected]
    )
    return pd.DataFrame(arr, index=index, columns=index)


@add_subpackage_method(TreeDistanceAPI)
def get_descendant_dists(
    tree: ToyTree,
    node: Query = None,
    topology_only: bool = False,
) -> Dict[Node, float]:
    """Return {Node: distance} for descendants of a node (default=root).

    Distance is measured by the sum of edge lengths separating them,
    unless `topology_only` is True, in which case it is the number of
    edges separating them.

    The starting node is included at zero, followed by descendants in
    preorder (left to right). All distances are prepared and validated
    before the first result is yielded. This takes linear time and storage
    in the requested subtree, and excludes its incoming edge.

    Example
    -------
    >>> tree = toytree.rtree.unittree(5, seed=123)
    >>> ndict = tree.distance.get_descendant_dists()
    >>> # The root is first, at distance zero.
    """
    return dict(iter_descendant_dists(tree, node, topology_only))


@add_subpackage_method(TreeDistanceAPI)
def iter_descendant_dists(
    tree: ToyTree,
    node: Query = None,
    topology_only: bool = False,
) -> Iterator[Tuple[Node, float]]:
    """Yield (Node, distance) pairs below a selected node (default=root).

    Distance is measured as the sum of edge lengths between Nodes,
    unless `topology_only` is True, in which case it is the number of
    edges separating them.

    The starting node is included at zero, followed by descendants in
    preorder (left to right). All distances are prepared and validated
    before the first result is yielded. This takes linear time and storage
    in the requested subtree, and excludes its incoming edge.

    Example
    -------
    >>> tree = toytree.rtree.unittree(5, seed=123)
    >>> list(tree.distance.iter_descendant_dists())
    >>> # The root is first, at distance zero.
    """
    validate_boolean(topology_only, "topology_only")
    node = select_node(tree, node, default_root=True)
    # Prepare all results before yielding, so no partial traversal escapes
    # when a later edge or cumulative distance is invalid.
    nodes = list(node.traverse("preorder"))
    if not topology_only:
        validate_lengths(nodes[1:])
    distances = {node: 0 if topology_only else 0.0}
    for desc in nodes[1:]:
        distances[desc] = (
            distances[desc.up] + 1
            if topology_only
            else checked_distance_add(distances[desc.up], desc.dist)
        )
    yield from distances.items()


@add_subpackage_method(TreeDistanceAPI)
def get_farthest_node(
    tree: ToyTree,
    node: Query = None,
    topology_only: bool = False,
    descendants_only: bool = False,
) -> Node:
    """Return the farthest Node from a selected Node.

    Weighted lengths must be finite and nonnegative within the search
    domain. Root stems are excluded; overflowing distances raise ToytreeError.

    Note
    ----
    If >1 Nodes are equally distant the one w/ lowest idx is returned.
    See `get_node_distance_matrix` or `iter_descendant_dists` for other
    options to visit multiple equally distant Nodes.

    Parameters
    ----------
    tree: ToyTree
        The ToyTree on which to measure Node distances.
    node: int, str, Node, or None
        Starting node selected by index, name, regex, or owned Node.
        None (the default) selects the root.
    topology_only: bool
        If True distances are measured as number of edges between
        Nodes rather than by the sum of edge distances.
    descendants_only: bool
        If True then the farthest Node is only searched among the
        descendants of the 'node' query, or the root is no Node was
        selected. If False then the farthest Node is searched across
        the entire tree using a linear traversal.
    """
    validate_boolean(topology_only, "topology_only")
    validate_boolean(descendants_only, "descendants_only")
    node = select_node(tree, node, default_root=True)
    distances = (
        get_descendant_dists(tree, node, topology_only)
        if descendants_only
        else _distances_from_node(tree, node, topology_only)
    )
    return max(distances, key=lambda n: (distances[n], -n.idx))


@add_subpackage_method(TreeDistanceAPI)
def get_farthest_node_distance(
    tree: ToyTree,
    node: Query = None,
    topology_only: bool = False,
    descendants_only: bool = False,
) -> float:
    """Return distance to the farthest Node from a selected Node.

    Weighted lengths must be finite and nonnegative within the search
    domain. Root stems are excluded; overflowing distances raise ToytreeError.
    The search is linear in its domain and does not construct a matrix.

    Parameters
    ----------
    tree: ToyTree
        The ToyTree on which to measure Node distances.
    node: int, str, Node, or None
        Starting node; None (the default) selects the root.
    topology_only: bool
        If True distances are measured as number of edges between
        two Nodes, rather than the sum of edge distances.
    descendants_only: bool
        If True then the farthest descendant Node is returned, rather
        than the farthest Node spanning any path on the tree.
    """
    validate_boolean(topology_only, "topology_only")
    validate_boolean(descendants_only, "descendants_only")
    node = select_node(tree, node, default_root=True)
    if descendants_only:
        return max(i[1] for i in iter_descendant_dists(tree, node, topology_only))
    return max(_distances_from_node(tree, node, topology_only).values())


def _distances_from_node(tree, source, topology_only):
    """Traverse the undirected tree once instead of allocating a matrix."""
    distances = {source: 0 if topology_only else 0.0}
    stack = [source]
    while stack:
        node = stack.pop()
        neighbors = list(node.children) + ([node.up] if node.up is not None else [])
        for neighbor in neighbors:
            if neighbor in distances:
                continue
            owner = node if neighbor is node.up else neighbor
            if not topology_only:
                validate_lengths([owner])
            distances[neighbor] = (
                distances[node] + 1
                if topology_only
                else checked_distance_add(distances[node], owner.dist)
            )
            stack.append(neighbor)
    return distances


if __name__ == "__main__":
    import toytree
    # TREE = toytree.rtree.unittree(10, seed=123)
    # print(TREE.draw())
    # print(get_node_distance_matrix(TREE, True))

    TREE = toytree.rtree.unittree(5, seed=123)
    print(TREE.distance.get_farthest_node(5))
    print(get_node_path(TREE, 0, 5))
    TREE.treenode.draw_ascii()

    print(get_node_distance_matrix(TREE, df=True))
    print(get_tip_distance_matrix(TREE, df=True))
