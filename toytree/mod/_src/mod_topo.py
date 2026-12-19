#!/usr/bin/env python

"""Topology manipulation functions for ToyTrees.

This module includes function for manipulating ToyTrees by adding,
removing, or changing the relationships among TreeNodes. It is the
preferred way for users to modify tree topologies, compared to
editing TreeNodes directly, since it ensures that the TreeNodes
have a valid ToyTree coordinate structure when returned.

Most of these functions use a Query selector...

Methods
-------
Return ToyTree with some internal nodes collapsed.
>>> collapse_nodes(tree, ...)

Return ToyTree with one Node rotated (._children tuple order reversed).
>>> rotate_node(tree, ...)

Return a ToyTree connecting a subset of Nodes in a tree.
>>> prune(tree, ...)

Return a ToyTree with some tip Nodes removed.
>>> drop_tips(tree, ...)

Return ToyTree with one or more polytomies randomly resolved.
>>> resolve_polytomies(tree, ...)

Resolve one selected polytomy from user-defined split groups.
>>> resolve_node(tree, ...)

Add an internal node by splitting an edge to create new node.
>>> add_internal_node(tree, ...)

Add a tip node as a child of an existing Node.
>>> add_child_node()

Add a sister node as a child of the same existing parent Node
(synonymous with ``add_child()`` called on the parent).
>>> add_sister_node(tree, ...)

Add a parent-child pair to split an existing branch into two children
(new child Node, old child clade).
>>> add_internal_node_and_child()

Add a parent-child clade pair to split an existing branch.
>>> add_internal_node_and_subtree()

"""

import sys
from numbers import Real
from typing import Callable, Optional, Sequence, Tuple, TypeVar, Union

import numpy as np

from toytree.core.apis import TreeModAPI, add_subpackage_method, add_toytree_method
from toytree.core.node import Node
from toytree.core.tree import ToyTree
from toytree.mod._src._validation import atomic_edit, finite_nonnegative, valid_lengths
from toytree.utils import ToytreeError

Query = TypeVar("Query", str, int, Node)

__all__ = [
    "ladderize",
    "collapse_nodes",
    "remove_unary_nodes",
    "rotate_node",
    "extract_subtree",
    "prune",
    "drop_tips",
    "bisect",
    "resolve_polytomies",
    "resolve_node",
    "add_internal_node",
    "add_child_node",
    "add_sister_node",
    "add_internal_node_and_child",
    "add_internal_node_and_subtree",
    "remove_nodes",
    "merge_nodes",
]


@add_toytree_method(ToyTree)
@add_subpackage_method(TreeModAPI)
def ladderize(tree: ToyTree, direction: bool = False, inplace: bool = False) -> ToyTree:
    """Return a ladderized tree (ordered descendants).

    In a ladderized tree nodes are rotated so that the left/
    right child always has fewer/more descendants.

    Parameters
    ----------
    direction: bool
        If False then child Nodes are sorted (left to right) from
        smallest to largest number of descendants. If True they are
        sorted in the reverse order.
    """
    # get a copy of the tree to modify
    nself = tree if inplace else tree.copy()
    direction = bool(direction)  # needed to ensure invert below against int arg

    # visit all nodes from tips to root recording size on the way
    sizes = {}
    for nidx in range(tree.nnodes):
        node = nself[nidx]

        # get node size
        if node.is_leaf():
            sizes[node.idx] = 1
        else:
            sizes[node.idx] = sum(sizes[child.idx] for child in node.children)
            node._children = tuple(
                sorted(
                    node._children,
                    key=lambda x: sizes[x.idx],
                    reverse=direction,
                )
            )

    # update idx labels for new tree ladderization
    nself._update()
    return nself


@add_subpackage_method(TreeModAPI)
@atomic_edit
def collapse_nodes(
    tree: ToyTree,
    *query: Query,
    min_dist: Optional[float] = 1e-6,
    min_support: Optional[float] = 0,
    inplace: bool = False,
) -> ToyTree:
    """Return ToyTree with some internal nodes collapsed.

    Nodes can be entered as Node instances, Node names strings,
    or Node int idx labels, and/or Nodes can be selected by
    minimum dist or support values. Selected Nodes are collapsed
    into multi-furcating polytomies. For example, set
    min_support=50 to collapse all nodes with support < 50, and/or
    select Node idx 10 to collapse Node 10.

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. Names select individual nodes; to select their
        ancestor instead, use `tree.get_mrca_node('name1', 'name2')`.
    min_dist: float or None
        Collapse incoming lengths strictly below this threshold. None disables
        length filtering; the Python default remains 1e-6.
    min_support: float or None
        Collapse support strictly below this threshold, in its stored units.
        None disables support filtering. Missing support does not match.
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    Note
    ----
    This cannot be used to remove the root Node. To collapse the root
    into a polytomy use `toytree.mod.unroot`, or collapse the Node(s)
    directly below the root Node.

    Criteria are combined by union and evaluated before editing. Only non-root
    internal nodes are eligible; tip and root selections are ignored. Children
    replace their parent in sibling order, retaining relative tip order. Each
    child inherits the removed incoming length, preserving root-to-tip distances
    but not necessarily pairwise tip distances. Unselected unary nodes remain.

    Retained nodes keep their data; removed-node data are discarded, not merged
    into children. Metadata for features whose last attribute was removed are
    discarded too. Invalid lengths, support used for filtering, or overflowing
    sums fail without partially changing the input, including inplace=True.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(ntips=12)
    >>> tree.mod.collapse_nodes(14)
    >>> tree.mod.collapse_nodes(tree.get_mrca_node('r1', 'r2').idx)
    >>> tree.mod.collapse_nodes(tree.get_mrca_node('~r[1-4]').idx)
    >>> tree = tree.set_node_data("dist", {22: 0.005, 21: 0.005})
    >>> tree = tree.set_node_data("support", {20: 50}, default=100)
    >>> tree = tree.mod.collapse_nodes(min_dist=0.01, min_support=45)
    """
    valid_lengths(tree)
    if min_dist is not None:
        min_dist = finite_nonnegative(min_dist, "min_dist")
    if min_support is not None:
        if isinstance(min_support, (bool, np.bool_)):
            raise ToytreeError("min_support must be finite.")
        try:
            min_support = float(min_support)
        except (TypeError, ValueError) as exc:
            raise ToytreeError("min_support must be finite.") from exc
        if not np.isfinite(min_support):
            raise ToytreeError("min_support must be finite.")
        from toytree.data._src.metadata.validation import is_missing_scalar

    explicit = set(tree.get_nodes(*query)) if query else set()
    indices = []
    for node in tree[tree.ntips : -1]:
        below_support = False
        if min_support is not None and not is_missing_scalar(node.support):
            if (
                isinstance(node.support, (bool, np.bool_))
                or not isinstance(node.support, Real)
                or not np.isfinite(node.support)
            ):
                raise ToytreeError(
                    f"Node {node.idx} support must be finite numeric data or missing."
                )
            below_support = node.support < min_support
        if (
            node in explicit
            or below_support
            or (min_dist is not None and node.dist < min_dist)
        ):
            indices.append(node.idx)

    if not inplace:
        tree = tree.copy()
    original_features = set(tree.features)
    # Indices are postorder: descendants are collapsed before their ancestors.
    for idx in indices:
        node = tree[idx]
        parent = node.up
        children = node.children
        lengths = [float(child.dist) + float(node.dist) for child in children]
        if not np.isfinite(lengths).all():
            raise ToytreeError("Collapsed branch lengths overflow.")
        position = parent.children.index(node)
        parent._children = (
            parent.children[:position] + children + parent.children[position + 1 :]
        )
        for child, length in zip(children, lengths):
            child._up = parent
            child._dist = length
        node._up = None
        node._children = ()
        node._idx = -1
    tree._update()
    lost = original_features - set(tree.features)
    if lost:
        tree.remove_features(*lost, inplace=True)
    return tree


@add_subpackage_method(TreeModAPI)
@atomic_edit
def merge_nodes(
    tree: ToyTree,
    merge_method: Union[Callable, str] = "name",
    selection_method: Callable = min,
    inplace: bool = False,
) -> ToyTree:
    r"""Return ToyTree with one or more Nodes merged based on a Callable.

    Merging means to discard at least one tip and one internal Node
    while keeping one child node that inherits its parents dists. An
    example use case for this is to compress duplicate tips in a clade
    into a single representative.

                    |                 |
                   2()                |
                   /  \     --->      |
                0(a)  1(a)           0(a)

    Parameters
    ----------
    merge_method: Callable or str
        Two options: (1) A function that returns True if a Node should
        be merged; or (2) A feature name for which a Node will be
        merged if all descendant leaves share the same feature value.
    selection_method: Callable
        A function that returns a single Node from a collection of
        Nodes. The default func `min` will return the Node with
        the lowest idx index.
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    See Also
    --------
    `toytree.mod.remove_nodes`

    Example
    -------
    >>> tree = toytree.rtree.unittree(5, seed=123)
    >>> tree1 = tree.mod.add_internal_node_and_child("r1", name="r1")
    >>> # merge nodes with identical leaf names.
    >>> tree2 = tree1.mod.merge_nodes("name")
    >>> # more verbose example to do the same
    >>> merge_method = lambda x: len(set(x.iter_leaf_names())) == 1
    >>> tree2 = tree1.mod.merge_nodes(merge_method)
    >>> toytree.mtree([tree1, tree2]).draw();
    """
    # Callbacks see only a work copy, even when they mutate or raise.
    original = tree
    tree = tree.copy()
    if isinstance(merge_method, str):
        feature = merge_method

        def criterion(node):
            return len({getattr(i, feature) for i in node.iter_leaves()}) == 1
    elif callable(merge_method):
        criterion = merge_method
    else:
        raise ToytreeError("merge_method must be a feature name or callable.")
    if not callable(selection_method):
        raise ToytreeError("selection_method must be callable.")
    selected = set()
    for node in list(tree.traverse("preorder")):
        if node.is_leaf() or node in selected:
            continue
        decision = criterion(node)
        if not isinstance(decision, (bool, np.bool_)):
            raise ToytreeError("merge_method must return a boolean.")
        if decision:
            leaves = list(node.iter_leaves())
            keep = selection_method(leaves)
            if not isinstance(keep, Node) or keep not in leaves:
                raise ToytreeError("selection_method must return one descendant tip.")
            selected.update(n for n in node.iter_descendants() if n is not keep)
    result = remove_nodes(tree, *selected, inplace=False)
    result = remove_unary_nodes(result)
    if inplace:
        original.treenode = result.treenode
        original._feature_metadata = result.feature_metadata
        original._update()
        return original
    return result


@add_subpackage_method(TreeModAPI)
@atomic_edit
def remove_nodes(
    tree: ToyTree,
    *query: Query,
    preserve_dists: bool = True,
    inplace: bool = False,
) -> ToyTree:
    """Return ToyTree with one or more Nodes removed.

    If multiple Nodes are entered they are removed in a postorder
    traversal of the tree. Nodes can be selected using Node Queries.

    Parameters
    ----------
    *query: str, int, or Node
        The Node to rotate can be selected by entering the Node object,
        or its idx label, or name str. For internal Nodes, multiple
        queries can be entered and their MRCA will be rotated.
    preserve_dists: bool
        If True then children inherit the dist values of their
        deleted parents so that their dist value reaches their
        grandparents original height. If False, children retain
        their original dist but are connected to their grandparent.
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    See Also
    --------
    `toytree.mod.remove_unary_nodes`

    Example
    -------
    >>> # remove a tip leaving behind a unary internal Node.
    >>> tree = toytree.rtree.unittree(5, seed=123)
    >>> tree = toytree.mod.remove_node(tree, "r0")
    """
    nodes = () if not query else tree.get_nodes(*query)
    if not inplace:
        tree = tree.copy()
        nodes = [tree[i.idx] for i in nodes]
    selected = set(nodes)

    # removing every connected node would leave an invalid empty tree
    if selected and all(n in selected for n in tree[: tree.ntips]):
        raise ToytreeError("Cannot remove all nodes from the tree.")

    root = tree.treenode
    root_selected = root in selected

    # postorder idx traversal
    for node in tree:
        if node in selected and node is not root:
            node._delete(preserve_dists, prevent_unary=False)

    # deleting the root requires selecting a remaining internal child to
    # become the new root. We disallow promoting a leaf to internal here.
    if root_selected:
        children = list(root.children)
        new_root = next((node for node in children if not node.is_leaf()), None)
        if new_root is None:
            raise ToytreeError(
                "Cannot remove root Node when all remaining root children are tips."
            )
        for child in children:
            if child is not new_root:
                new_root._add_child(child)
        new_root._up = None
        new_root._dist = 0.0
        new_root.support = np.nan
        root._children = ()
        root._up = None
        root._idx = -1
        tree.treenode = new_root

    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def remove_unary_nodes(tree: ToyTree, inplace: bool = False) -> ToyTree:
    r"""Return ToyTree with any unary Nodes removed.

                4     remove_unary_nodes     4
               / \                          / \
              3   2         ------>        /   \
             /     \                      /     \
            0       1                    0       1

    Parameters
    ----------
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    Example
    -------
    >>> # add two unary Nodes then remove them.
    >>> tree = toytree.rtree.unittree(5, seed=123)
    >>> tree = toytree.mod.add_internal_node(tree, "~r[0-2]", name="i")
    >>> tree = toytree.mod.add_internal_node(tree, "~r[0-1]", name="j")
    >>> tree = toytree.mod.remove_unary_nodes(tree)
    """
    tree = tree if inplace else tree.copy()
    for node in tree.traverse("postorder"):
        # Only collapse true unary nodes. Polytomies (nchildren > 2) are valid
        # and must be retained unchanged.
        if len(node.children) != 1:
            continue
        new_parent = node._up
        # Root is handled in the separate loop below.
        if new_parent is None:
            continue
        true_node = node._children[0]
        new_parent._add_child(true_node)
        new_parent._remove_child(node)
        true_node._dist += node._dist

    # Promote through any unary root chain so returned trees are normalized.
    while len(tree.treenode.children) == 1:
        old_root = tree.treenode
        new_root = old_root.children[0]
        new_root._up = None
        new_root._dist = 0.0
        new_root.support = np.nan
        old_root._children = ()
        old_root._up = None
        old_root._idx = -1
        tree.treenode = new_root

    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def rotate_node(tree: ToyTree, *query: Query, inplace: bool = False) -> ToyTree:
    """Return ToyTree with one Node rotated (children order reversed).

    Rotates *only one Node per call*. Internal Nodes can be selected
    by idx label, or by entering multiple tip Node names from which the
    MRCA will be selected and rotated.

    Parameters
    ----------
    *query: str, int, or Node
        The Node to rotate can be selected by entering the Node object,
        or its idx label, or name str. For internal Nodes, multiple
        queries can be entered and their MRCA will be rotated.
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10)
    >>> toytree.mod.rotate_node(tree, 12)
    >>> toytree.mod.rotate_node(tree, 'r0', 'r1')
    >>> toytree.mod.rotate_node(tree, '~r[0-3]$')
    >>> # Can chain multiple calls together:
    >>> tree.mod.rotate_node(14).mod.rotate_node(13).mod.rotate_node(12)
    """
    node = tree.get_mrca_node(*query)
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]
    node._children = tuple(node.children[::-1])
    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def extract_subtree(
    tree: ToyTree, *query: Query, include_stem: bool = False
) -> ToyTree:
    r"""Return a subtree/clade extracted from a larger tree as a ToyTree.

                4      extract_subtree (3)
               / \
              3   \         ------>          3
             / \   \                        / \
            0   1   2                      0   1

    Note
    ----
    The returned subtree is a copy of the subtree from the original;
    the original tree is not affected. By default the new root distance
    is zero; lengths within the clade are unchanged.

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors (Node object, names, or idx labels)
        from which the MRCA is found. This will serve as the root Node
        of the returned tree.
    include_stem: bool, default=False
        Retain the selected node's incoming branch length on the new root.
        If False, set that root distance to zero. This does not retain the
        original root or the full path leading to the selected clade.

    Notes
    -----
    Descendant order, branch lengths, and stored values are retained. Data
    outside the clade are discarded, including metadata for features with no
    remaining stored attributes. Branch lengths must be finite and nonnegative.

    See Also
    --------
    `toytree.mod.bisect`
    `toytree.mod.prune`
    `toytree.mod.drop_tips`

    Example
    -------
    >>> tree = toytree.tree("((a,b),c);")
    >>> subtree = tree.mod.extract_subtree('a', 'b')
    >>> toytree.mtree([tree, subtree]).draw('p')
    """
    if not isinstance(include_stem, (bool, np.bool_)):
        raise ToytreeError("include_stem must be Boolean.")
    valid_lengths(tree)
    original_features = set(tree.features)
    node = tree.get_mrca_node(*query)
    subtree = ToyTree(node.copy(detach=True))
    if not include_stem:
        subtree.treenode._dist = 0.0
    subtree._feature_metadata = tree.feature_metadata
    lost = original_features - set(subtree.features)
    if lost:
        subtree.remove_features(*lost, inplace=True)
    return subtree


@add_subpackage_method(TreeModAPI)
def bisect(
    tree: ToyTree,
    *query: Query,
    reroot: bool = False,
    dist_partition: float = 1.0,
) -> Tuple[ToyTree, ToyTree]:
    """Return independent descendant and remainder trees after cutting an edge.

    Select the cut using one or more names, indices, or Nodes; multiple
    selectors identify their MRCA. The input tree is unchanged. The
    descendant tree retains the cut length as its stem. In the remainder,
    the cut's parent is suppressed unless it is the original root.

    Selecting a binary root returns its two child clades. Only in this
    case, ``dist_partition`` assigns a fraction (0 through 1) of their
    combined stem length to the first clade and the remainder to the
    second. Other selections require the default ``dist_partition=1``.
    An unrooted root selection and ``reroot=True`` are unsupported; reroot
    explicitly before cutting if a different ancestral direction is needed.
    Node indices change. Feature values are copied, but annotations on
    suppressed or joined edges need biological reassessment.
    """
    dist_partition = finite_nonnegative(dist_partition, "dist_partition")
    if dist_partition > 1:
        raise ToytreeError("dist_partition must lie between zero and one.")
    if reroot:
        raise ToytreeError(
            "bisect(reroot=True) is not implemented; root the tree first."
        )

    # allow node query from outside tree
    node = tree.get_mrca_node(*query)
    tree = tree.copy()
    node = tree[node.idx]

    # if treenode selected on an unrooted tree raise error
    if node.is_root() and not tree.is_rooted():
        msg = (
            "cannot bisect on treenode of an unrooted tree. "
            "Select one of its children."
        )
        raise ToytreeError(msg)

    # if treenode selected on a rooted tree return child subtrees
    elif node.is_root() and tree.is_rooted():
        children = tree.treenode.children
        left = tree.mod.extract_subtree(children[0], include_stem=True)
        right = tree.mod.extract_subtree(children[1], include_stem=True)
        # optionally re-partition dist root edge dist among children
        if dist_partition is not None:
            total_dist = left.treenode.dist + right.treenode.dist
            left.treenode._dist = total_dist * dist_partition
            right.treenode._dist = total_dist * (1.0 - dist_partition)
        return left, right

    if dist_partition != 1.0:
        raise ToytreeError(
            "dist_partition is supported only when bisecting a binary root."
        )
    # root on node; detach two child clades; assign dists
    # rtree = tree.root(node)
    # pdist = sum(i.dist for i in rtree.treenode.children)
    # left, right = rtree.treenode.children

    # cleanup original tree
    ndist = node._dist
    if node.up and not node.up.is_root():
        node.up._delete()
    subtree = ToyTree(node._detach())
    subtree._feature_metadata = tree.feature_metadata
    subtree.treenode._dist = ndist
    tree._update()
    return (subtree, tree)
    # unroot the trees
    # if not reroot:
    #     if left.ntips > 2:
    #         left.unroot(inplace=True)
    #     if right.ntips > 2:
    #         right.unroot(inplace=True)
    # return partitioned dist on rooted trees
    # else:
    #     # force to be in [0, 1]
    #     dist_partition = max(0, min(1, dist_partition))
    #     alt_partition = 1 - dist_partition
    #     left.treenode._dist = pdist - (pdist * dist_partition)
    #     right.treenode._dist = pdist - (pdist * alt_partition)
    # return (left, right)


def _prune_selected(tree, nodes, preserve_dists, require_root, include_stem):
    """Edit a work tree in postorder, retaining each child's sibling position."""
    original_features = set(tree.features)
    selected = set(nodes)
    root = tree.treenode
    if not require_root:
        counts = [0] * tree.nnodes
        for node in tree:
            counts[node.idx] += node in selected
            if counts[node.idx] == len(selected):
                root = node
                break
            if node.up is not None:
                counts[node.up.idx] += counts[node.idx]
    selected.add(root)
    stem = root.dist
    retained = {}
    for node in list(root.traverse("postorder")):
        children = tuple(
            retained[id(c)] for c in node.children if retained[id(c)] is not None
        )
        if node in selected or len(children) > 1:
            node._children = children
            for child in children:
                child._up = node
            retained[id(node)] = node
            continue
        # Unselected leaves disappear; unary paths contribute to one edge.
        child = children[0] if children else None
        if child is not None and preserve_dists:
            length = float(child.dist) + float(node.dist)
            if not np.isfinite(length):
                raise ToytreeError("Pruned branch lengths overflow.")
            child._dist = length
        retained[id(node)] = child
        node._children = ()
        node._up = None
        node._idx = -1
    root._up = None
    root._dist = stem if include_stem else 0.0
    tree.treenode = root
    tree._update()
    lost = original_features - set(tree.features)
    if lost:
        tree.remove_features(*lost, inplace=True)
    return tree


@add_subpackage_method(TreeModAPI)
@atomic_edit
def prune(
    tree: ToyTree,
    *query: Query,
    preserve_dists: bool = True,
    require_root: bool = False,
    inplace: bool = False,
    include_stem: bool = False,
) -> ToyTree:
    r"""Return a tree w/ the minimal edges connecting a subset of Nodes.

    All nodes not included in the entered 'nodes' list will be
    removed from the topology, and the minimal spanning edges to
    connect the remaining nodes are retained. The original root node
    is preserved if 'require_root=True', otherwise the lowest
    mrca connecting the selected nodes will be kept as the new root.

                4      prune([0,1])
               / \
              3   \      ------>        3
             / \   \                   / \
            0   1   2                 0   1
    # min spanning tree of 0,1 involves only nodes 0,1,3

                4      prune([0,1])     4
               / \    require_root=1    |
              3   \      ------>        3
             / \   \                   / \
            0   1   2                 0   1
    # min spanning tree of 0,2 does not require node 4 but it is kept.

                4      prune([0,2])      4
               / \   preserve_dists=0   / \
              3   \      ------>       0   \
             / \   \                        \
            0   1   2                        2
    # min spanning tree of 0,2 involves only 0,2,4 (node 3 is excluded).
    # if preserve_dists=False its dist is also discarded.

                4    prune([0,2,3])      4
               / \                      / \
              3   \      ------>       3   \
             / \   \                  /     \
            0   1   2                0       2
    # min spanning tree of 0,2,3 only excludes Node 1. Internal nodes
    # are kept if selected in query, even if they are unary.

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. You can select tip Nodes and/or internal
        Nodes to be kept in the tree.
    preserve_dists: bool
        If True then the edge lengths of internal nodes that are
        removed are merged into the 'dist' attribute of their
        descendant node that is preserved.
    require_root: bool
        If True then the root node is always preserved. If False
        then the root is only preserved if is it the mrca of the
        selected nodes, otherwise the mrca Node is returned.
    inplace: bool
        If True then the original tree is changed in-place, and also
        returned, else a copy is returned and original is unchanged.
    include_stem: bool, default=False
        Retain the original incoming length of the returned root; otherwise
        set its distance to zero. Unlike require_root, this does not retain
        ancestors or their connecting paths. With require_root=True, this
        controls the original root's own stem. preserve_dists controls
        branch lengths within the retained tree, independently of this flag.

    Notes
    -----
    Retained tips preserve their relative order. An explicitly selected internal
    node remains even if unary, or becomes a tip if no descendants are selected;
    use extract_subtree to retain an entire clade. An empty Python query selects
    all nodes (the CLI requires an explicit selection).

    With preserve_dists=True, distances among retained nodes are preserved.
    require_root=True also preserves paths from the original root. Otherwise
    paths above the new root are discarded; include_stem retains only its
    original incoming length. Removed-node data are not aggregated. Surviving
    values and metadata remain; metadata with no remaining attributes is removed.
    Lengths must be finite and nonnegative, and sums must not overflow. Failed
    in-place operations leave the original tree unchanged.

    Examples
    --------
    >>> tree = toytree.tree("((a,b)ab,c)r;")
    >>> tree.mod.prune("a", "b", require_root=False)
    >>> # (a,b)ab;
    >>> tree.mod.prune("a", "b", require_root=True)
    >>> # ((a,b)ab)r;
    >>> tree.mod.prune("a", "b", "ab", require_root=False)
    >>> # (a,b)ab;
    >>> tree.mod.prune("a", "b", "ab", require_root=True)
    >>> # ((a,b)ab)r;
    """
    for name, value in (
        ("include_stem", include_stem),
        ("require_root", require_root),
        ("preserve_dists", preserve_dists),
    ):
        if not isinstance(value, (bool, np.bool_)):
            raise ToytreeError(f"{name} must be Boolean.")
    valid_lengths(tree)
    nodes = tree.get_nodes(*query)
    if not inplace:
        tree = tree.copy()
        nodes = [tree[i.idx] for i in nodes]
    return _prune_selected(tree, nodes, preserve_dists, require_root, include_stem)


@add_subpackage_method(TreeModAPI)
@atomic_edit
def drop_tips(
    tree: ToyTree,
    *query: Query,
    inplace: bool = False,
) -> ToyTree:
    """Return a ToyTree with some tip Nodes removed.

    The ToyTree with the selected tip Nodes (and any remaining internal
    nodes without children) are removed while retaining the original
    edge lengths between remaining nodes. This is effectively the
    inverse of `prune`. Tip names can be selected using a Query method
    of Node instances, Node names, or Node idx int labels. Only
    selected tip Nodes affect the result.

    Parameters
    ----------
    tree: ToyTree
        An input ToyTree to perform function on.
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels.
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    Notes
    -----
    Preserve the original root and its stem, including a unary root. Retained
    tips stay in their original relative order, and their pairwise distances
    remain unchanged. Unaffected unary nodes remain. Internal-node selections
    are ignored with a warning. Removed-node data are discarded, and metadata
    declarations with no remaining attributes are removed. Invalid lengths or
    overflowing sums fail atomically, including inplace=True.

    See Also
    --------
    `mod.extract_subtree`
        Extract a complete clade from a tree as a new ToyTree.
    `mod.prune`
        Extract the minimal spanning tree from a tree that connects
        a subset of tip or internal Nodes.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10)
    >>> tree.mod.drop_tips(1, 2, 3).draw()
    >>> tree.mod.drop_tips('~r[0-3]$').draw()
    >>> tree.mod.drop_tips('r1', 'r2')
    """
    if not query:
        raise ValueError("No nodes selected. Enter a node query.")
    valid_lengths(tree)
    nodes = tree.get_nodes(*query)
    if not inplace:
        tree = tree.copy()
        nodes = [tree[i.idx] for i in nodes]
    dropped = {node for node in nodes if node.is_leaf()}
    tips = set(tree[:tree.ntips])
    if dropped == tips:
        raise ValueError("Cannot drop all tips from the tree.")
    # Only suppress unary ancestors affected by removal. Unrelated unary nodes
    # are part of the existing Python drop_tips contract and remain intact.
    affected = {ancestor for node in dropped for ancestor in node.iter_ancestors()}
    keep = (tips - dropped) | {
        node for node in tree[tree.ntips:] if node not in affected
    }
    ignored_internal = any(not node.is_leaf() for node in nodes)
    result = _prune_selected(tree, keep, True, True, True)
    if ignored_internal:
        print("Only tip Nodes are removed. See `mod.remove_nodes`.", file=sys.stderr)
    return result


@add_subpackage_method(TreeModAPI)
def resolve_polytomies(
    tree: ToyTree,
    *query: Query,
    dist: float = 1e-6,
    support: float = np.nan,
    recursive: bool = True,
    seed: Optional[int] = None,
    inplace: bool = False,
) -> ToyTree:
    """Return ToyTree with one or more polytomies randomly resolved.

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. If no Nodes are selected then ALL nodes
        that are multifurcating will be resolved.
    dist: float
        The dist value to set on newly created nodes.
    support: float or np.nan
        The support value to set on newly created nodes.
    recursive: bool
        Recursively resolve nested polytomies (default=True); if False
        then a n-tomy will only be resolved into a (n-1)-tomy.
    seed: int or None
        A seed for numpy random generator for reproducible resolving.
    inplace: bool
        If True then the original tree is changed in-place, and
        returned, rather than leaving original tree unchanged.

    Examples
    --------
    >>> tree = toytree.tree("((a,b,c),d);")
    >>> tree.mod.resolve_polytomies().draw();
    """
    valid_lengths(tree)
    if dist is not None:
        dist = finite_nonnegative(dist, "dist")
    try:
        support = float(support)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("support must be numeric or NaN.") from exc
    if np.isinf(support):
        raise ToytreeError("support must be finite or NaN.")
    nodes = tree.get_nodes(*query)
    if not inplace:
        tree = tree.copy()
        nodes = [tree[i.idx] for i in nodes]
    rng = np.random.default_rng(seed)

    for node in nodes:
        _resolve_nodes(
            node=node, dist=dist, support=support, rng=rng, recursive=recursive
        )
    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def resolve_node(
    tree: ToyTree,
    *query: Query,
    splits: Sequence[Sequence[Query]],
    dist: float = 1.0,
    support: float = np.nan,
    inplace: bool = False,
) -> ToyTree:
    """Resolve one selected polytomy using user-defined descendant splits.

    This function restructures the immediate children of one selected
    Node into one or more grouped clades according to `splits`. Existing
    relationships below each current child are preserved exactly. If a
    requested split would divide descendants of an existing child clade,
    a ToytreeError is raised.

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors used to find a single target Node by
        MRCA. The selected Node is the polytomy to resolve.
    splits: Sequence[Sequence[Query]]
        Split specification as groups of Query tokens. Each inner group
        is expanded to descendant tip Nodes. Groups must be disjoint.
        Any descendant tips under the target not covered by user groups
        are added as one trailing remainder group.
    dist: float
        Edge length assigned to newly created internal grouping Nodes.
        Default is 1.0.
    support: float
        Support value assigned to newly created internal grouping Nodes.
        Default is np.nan.
    inplace: bool
        If True, modify and return the input tree. If False, return a
        modified copy.

    Returns
    -------
    ToyTree
        A tree with the selected Node resolved according to `splits`.

    Raises
    ------
    ToytreeError
        Raised if split groups overlap, include tips outside the target
        clade, fail to produce two-or-more groups, or conflict with
        existing deeper child clades.

    Examples
    --------
    >>> tree = toytree.tree("((a,b,c,d,e)X,f)R;")
    >>> tree2 = tree.mod.resolve_node(
    ...     "X",
    ...     splits=[["a", "b"], ["~[cd]$"]],
    ... )
    """
    valid_lengths(tree)
    if dist is not None:
        dist = finite_nonnegative(dist, "dist")
    try:
        support = float(support)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("support must be numeric or NaN.") from exc
    if np.isinf(support):
        raise ToytreeError("support must be finite or NaN.")
    if not query:
        raise ToytreeError("resolve_node requires a Node query selector.")
    if not splits:
        raise ToytreeError("resolve_node requires one-or-more split groups.")

    # Select the target Node to resolve.
    node = tree.get_mrca_node(*query)

    # Resolve Node objects against the original before copying.
    splits = [
        [
            token.idx if isinstance(token, Node) and token in set(tree) else token
            for token in group
        ]
        if not isinstance(group, (str, bytes))
        else group
        for group in splits
    ]

    # Follow mod-method semantics: modify copy unless inplace=True.
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]

    # No-op for non-polytomies.
    if len(node.children) <= 2:
        return tree

    # Cache original child order and tip descendants under the target.
    orig_children = list(node.children)
    target_tips = set(node.iter_leaves())
    child_tipsets = {child: set(child.iter_leaves()) for child in orig_children}

    group_tipsets: list[set[Node]] = []
    for gidx, group in enumerate(splits):
        if isinstance(group, (str, bytes)):
            raise ToytreeError(
                f"splits[{gidx}] must be a sequence of Query tokens, not a string."
            )
        tokens = list(group)
        if not tokens:
            raise ToytreeError(f"splits[{gidx}] is empty.")
        try:
            matched_nodes = tree.get_nodes(*tokens)
        except Exception as exc:
            raise ToytreeError(
                f"splits[{gidx}] contains invalid Query tokens."
            ) from exc

        tips: set[Node] = set()
        for mnode in matched_nodes:
            tips.update(mnode.iter_leaves())
        if not tips:
            raise ToytreeError(f"splits[{gidx}] did not match any tips.")
        outside = tips - target_tips
        if outside:
            names = sorted(str(i.name) for i in outside)
            raise ToytreeError(
                f"splits[{gidx}] includes tips outside selected clade: {names!r}"
            )
        group_tipsets.append(tips)

    # Split groups must be disjoint.
    seen: set[Node] = set()
    for gidx, tips in enumerate(group_tipsets):
        overlap = seen.intersection(tips)
        if overlap:
            names = sorted(str(i.name) for i in overlap)
            raise ToytreeError(
                f"splits[{gidx}] overlaps previously selected tips: {names!r}"
            )
        seen.update(tips)

    # Add uncovered descendants as one trailing remainder group.
    remainder = target_tips - seen
    if remainder:
        group_tipsets.append(remainder)

    # Must define at least two groups to resolve a polytomy.
    if len(group_tipsets) < 2:
        raise ToytreeError(
            "split specification produced fewer than two effective groups."
        )

    # Map each tip to its split group index.
    tip_to_group: dict[Node, int] = {}
    for gidx, tips in enumerate(group_tipsets):
        for tip in tips:
            tip_to_group[tip] = gidx

    # Conflict check: each existing child clade must map to exactly one group.
    child_to_group: dict[Node, int] = {}
    for child, c_tips in child_tipsets.items():
        groups = {tip_to_group[i] for i in c_tips if i in tip_to_group}
        if len(groups) != 1:
            raise ToytreeError(
                "split specification conflicts with deeper relationships: "
                "an existing child clade would be divided across groups."
            )
        child_to_group[child] = next(iter(groups))

    # Preserve original child order within groups.
    group_children: list[list[Node]] = [[] for _ in range(len(group_tipsets))]
    for child in orig_children:
        group_children[child_to_group[child]].append(child)

    # Build the new target children in user-specified split order.
    new_children: list[Node] = []
    for children in group_children:
        if not children:
            continue
        if len(children) == 1:
            new_children.append(children[0])
            continue
        inode = Node(name="", dist=max(0.0, float(dist)), support=float(support))
        for child in children:
            inode._add_child(child)
        new_children.append(inode)

    # Reset target children tuple and parent pointers.
    node._children = tuple(new_children)
    for child in node._children:
        child._up = node

    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def add_internal_node(
    tree: ToyTree,
    *query: Query,
    dist: Optional[float] = None,
    name: Optional[str] = None,
    inplace: bool = False,
) -> ToyTree:
    r"""Add an internal node by splitting an edge to create new node.

    Splits a branch spanning from node (A) to its parent (B)
    to create a new internal unary node (C).

                B                      B          Example
               / \                    / \         -------
              /   \      ---->       C   \        query="A"
             /     \                /     \       name="C"
            A       X              A       X      dist=None

    See Also
    --------
    :func:`.add_child_node`:
        Add a new child Node. Useful to call after `add_internal_node`.
    :func:`.add_internal_node_and_child`:
        This combines `add_internal_node` with `add_child_node`.

    Note
    ----
    If the query selects the root Node then a new Node will be inserted
    above it which will become the new root Node.

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. If multiple are entered the MRCA node will
        be used as the base of the edge to split.
    dist: float
        The distance from the selected Node at which to insert
        the new Node. This will be set as the dist of the
        descendant (A) whereas the new Node's dist (C) will be
        the descendants prior dist minus this dist value. If
        no dist value is set then the edge midpoint is used, except
        for the special case of adding a Node above the root, which
        defaults to dist=1.0.
    name: Optional[str]
        A name string to apply to the new Node. Default="".
    inplace: bool
        Modify tree in place.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(ntips=5, seed=123)
    >>> tree = tree.mod.add_internal_node('r0', name="x")
    >>> tree.draw(ts='n', node_sizes=15, node_labels="name")
    """
    valid_lengths(tree)
    if dist is not None:
        dist = finite_nonnegative(dist, "dist")
    # expand query
    node = tree.get_mrca_node(*query)
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]

    # get insertion edge and dist of the new Node
    parent = node.up

    # ROOT: if no parent (b/c node is root) then simply add new parent
    if not parent:
        new_node = Node(name=name if name is not None else "", dist=1.0)
        new_node._add_child(node)
        node._dist = dist if dist is not None else 1.0
        tree.treenode = new_node
        tree._update()
        return tree

    # NORMAL: parent is not root.
    dist = dist if dist is not None else node.dist / 2.0
    if not node.dist >= dist >= 0:
        msg = f"the new Node dist must be >=0 and <={node.dist:.12g} (dist of {node})"
        raise ValueError(msg)

    # create the new Node and mend connections nearby
    new_node = Node(
        name=name if name is not None else "",
        dist=node.dist - dist,
    )

    # connect new_node to child (node) and grandparent (parent)
    node._dist = dist
    parent._remove_child(node)
    parent._add_child(new_node)
    new_node._up = parent
    new_node._children = (node,)
    node._up = new_node
    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def add_child_node(
    tree: ToyTree,
    *query: Query,
    name: Optional[str] = None,
    dist: Optional[float] = None,
    inplace: bool = False,
) -> ToyTree:
    r"""Add a child Node to existing Node on a tree.

    This function selects an existing Node to act as the parent, and
    inserts a new Node as a child of that parent. The new child's name
    and dist can be set. If no dist value is entered then the child's
    dist is set to match that of its new sister Nodes, or 1.0.

                B                      B          Example
               / \                    /|\         --------
              /   \      ---->       / | \        query="B"
             /     \                /  |  \       name="D"
            A       X              A   D   X      dist=None

    Parameters
    ----------
    *query: Query
        One or more Node queries (Node object, int idx label or str
        name) from which the MRCA is found. The new Node will be added
        as a child of the MRCA Node.
    name: str or None
        Name of the new child Node.
    dist: float or None
        Edge length (dist) of the new child Node. If None it will be
        set to the same length as its longest sister, unless no sisters
        exist, then it is set to 1.
    inplace: bool
        If True the tree is modified inplace and returned, else a copy
        is returned.

    See Also
    --------
    :func:`.add_internal_node`:
        Add a new internal Node. Useful as parent to a new child Node.
    :func:`.add_internal_node_and_child`:
        This combines `add_internal_node` with `add_child_node`.

    Example
    -------
    >>> tree = toytree.rtree.imbtree(5)
    >>> tree = tree.mod.add_child_node('r0', 'r1', 'r2', name="C")
    >>> tree.draw("p", layout="r", node_labels="name");
    """
    valid_lengths(tree)
    if dist is not None:
        dist = finite_nonnegative(dist, "dist")
    # expand query
    node = tree.get_mrca_node(*query)
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]

    # set dist to user value else to max sister's dist, else to 1.
    if dist is None:
        if node.children:
            dist = max(child.dist for child in node.children)
        else:
            dist = 1.0
    dist = max(0, dist)

    # create the new Node that will be a child.
    new_node = Node(name=name if name is not None else "", dist=dist)

    # add as a new child to end of parent's children
    node._add_child(new_node)
    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def add_sister_node(
    tree: ToyTree,
    *query: Query,
    name: Optional[str] = None,
    dist: Optional[float] = None,
    inplace: bool = False,
) -> ToyTree:
    r"""Add a sister Node to existing Node on a tree.

    This function selects an existing Node to act as the sister, and
    inserts a new Node as a child of the same parent. The new sister
    Node's name and dist can be set. If no dist value is entered then
    the its dist is set to match the max dist of its sister Nodes or 1.
    This function is equivalent to :func:`.add_child_node` but the
    query is used to select a sister rather than a parent.

                B                      B          Example
               / \                    /|\         --------
              /   \      ---->       / | \        query="A"
             /     \                /  |  \       name="D"
            A       X              A   D   X      dist=None

    See Also
    --------
    :func:`.add_internal_node`:
        Add a new internal Node. Useful as parent to a new sister Node.
    :func:`.add_internal_node_and_child`:
        This combines `add_internal_node` with `add_child_node`.

    Example
    -------
    >>> tree = toytree.rtree.imbtree(5)
    >>> tree = tree.mod.add_sister_node('r0', 'r1', 'r2', name="C")
    >>> tree.draw("p", layout="r", node_labels="name");
    """
    # expand query
    node = tree.get_mrca_node(*query)
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]

    if node.is_root():
        raise ToytreeError("Cannot add a sister to the root; use add_child_node().")
    # simply call add_child to the parent of the selected Node.
    parent = node._up
    return add_child_node(tree, parent, name=name, dist=dist, inplace=inplace)


@add_subpackage_method(TreeModAPI)
@atomic_edit
def add_internal_node_and_child(
    tree: ToyTree,
    *query: Query,
    name: Optional[str] = None,
    dist: Optional[float] = None,
    parent_dist: Optional[float] = None,
    parent_name: Optional[str] = None,
    inplace: bool = False,
) -> ToyTree:
    r"""Add a (parent, child) edge to split an existing branch.

    Splits a branch spanning from query node (A) to its parent (B)
    to create a new internal Node (C) and child Node (D). The new
    parent and child Nodes can be given names and dist values. If
    no value is entered for `parent_dist` then the parent Node is
    inserted at the midpoint of the edge. If a parent_dist value is
    entered then it must fit within the length of the query Node's
    dist or an error is raised. The new child Node dist is not
    constrained. If no value is entered then it will be automatically
    set to match the dist of its sister Node.

                B                      B          Example
               / \                    / \         --------
              /   \      ---->       C   \        query="A"
             /     \                / \   \       name="D"
            A       X              A   D   X      parent_name="C"

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. If multiple are entered the MRCA node will
        be used as the base of the edge to split.
    name: str
        Optional name for the new child node. Default="".
    dist: float
        The dist (edge length) of the new child Node. If None this will
        be set to match its max sister's dist, if present, else 1.
    parent_dist: float
        The dist (edge length) of the new internal parent Node. If
        None it is set to the edge midpoint. If a value is entered it
        must be >0 and < query Node dist.
    parent_name: str
        Optional name for the new internal parent node. Default="".
    inplace: bool
        If False (default) a copy of the original tree is returned.

    Example
    -------
    >>> tree = toytree.rtree.imbtree(5)
    >>> tree = tree.mod.add_internal_node_and_child(
    >>>     'r3', name="C", parent_name="P")
    >>> tree.draw(node_sizes=15, node_labels="name");
    """
    valid_lengths(tree)
    if dist is not None:
        dist = finite_nonnegative(dist, "dist")
    if parent_dist is not None:
        parent_dist = finite_nonnegative(parent_dist, "parent_dist")
    # expand query
    node = tree.get_mrca_node(*query)
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]

    # set parent name to something unique
    add_internal_node(tree, node, name=parent_name, dist=parent_dist, inplace=True)
    add_child_node(tree, node.up, name=name, dist=dist, inplace=True)
    return tree


@add_subpackage_method(TreeModAPI)
@atomic_edit
def add_internal_node_and_subtree(
    tree: ToyTree,
    *query: Query,
    subtree: ToyTree,
    subtree_stem_dist: Optional[float] = None,
    subtree_rescale: bool = False,
    parent_dist: Optional[float] = None,
    parent_name: Optional[str] = None,
    inplace: bool = False,
) -> ToyTree:
    r"""Add a subtree by splitting an edge to create a new parent.

    Node and inserting the subtree as a child (i.e., tree-grafting).

    Splits a branch spanning from node (A) to its parent (C) to
    create a new ancestral node (Z) from which a subtree (Y) will
    be inserted. The name of node (Z) and the stem dist of node (Y)
    can be set. By default, if left as None, the stem dist will be
    set to half the distance to the farthest leaf, and the subtree
    will be scaled to fill the other half distance so that it aligns
    as the farthest tip node distance.

            C                       C        Example
           / \                     Z \       -------
          /   \                   /\  \      query="A"
         /     \      ---->      /  Y  \     subtree=tree('(W,X)Y;')
        /       \               /  / \  \    parent_name="Z"
       A         B             A  W   X  B

    Parameters
    ----------
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. If multiple are entered the MRCA node will
        be used as the base of the edge to split.
    subtree: ToyTree or Node
        A subtree to insert into the target tree.
    subtree_stem_dist: float or None
        Edge length of the subtree stem dist (the subtree treenode
        dist value is ignored). If None it is set to half the dist of
        its sister clade.
    subtree_rescale: bool
        If True the subtree edges are rescaled to fit in the dist
        between the sister node height and stem.
    parent_dist: float or None
        Distance above the query Node at which the parent Node will be
        inserted. This length is constrained by the dist of the query
        Node. If None the midpoint of the edge is used.
    parent_name: str
        Optional name for the new internal parent node.
    inplace: bool
        If False (default) a copy of the original tree is returned.

    See Also
    --------
    ...

    Note
    ----
    On speed...

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10, seed=123)
    >>> subtree = tree.mod.extract_subtree("r0", "r1", "r2")
    >>> new_tree = tree.mod.add_internal_node_and_subtree(
    >>>     "r4", subtree=subtree, subtree_rescale=True)
    >>> new_tree.draw();
    """
    valid_lengths(tree)
    if parent_dist is not None:
        parent_dist = finite_nonnegative(parent_dist, "parent_dist")
    if subtree_stem_dist is not None:
        subtree_stem_dist = finite_nonnegative(subtree_stem_dist, "subtree_stem_dist")
    # expand query while allowing for Node selector as input
    node = tree.get_mrca_node(*query)
    if not inplace:
        tree = tree.copy()
        node = tree[node.idx]

    # always copy the subtree and get as a detached Node.
    if isinstance(subtree, ToyTree):
        subtree = subtree.copy()
    elif isinstance(subtree, Node):
        subtree = ToyTree(subtree.copy(detach=True))
    elif isinstance(subtree, str):
        subtree = ToyTree(subtree)
    else:
        raise TypeError("subtree arg must be a ToyTree or Node instance.")

    # use a temporary parent name and set the proper name later. This
    # performs an _update call to relabel Node idxs and heights.
    valid_lengths(subtree)
    add_internal_node(tree, node, name=parent_name, dist=parent_dist, inplace=True)

    # Retain the inserted parent directly, avoiding name collisions.
    parent = node.up
    parent.name = parent_name if parent_name else ""

    # get STEM dist for the subtree parent Node
    if subtree_stem_dist is None:
        subtree_stem_dist = max(i.dist for i in parent.children) / 2.0

    # optional: scale subtree edges to fit in same dist as sister.
    if subtree_rescale:
        if subtree.nnodes > 1:
            remaining_dist = parent.height - subtree_stem_dist
            subtree = subtree.mod.edges_scale_to_root_height(remaining_dist)
        else:
            subtree_stem_dist = parent.children[0]._dist

    # add as a new child to end of parent's children
    parent._add_child(subtree.treenode)

    # set the subtree stem dist
    subtree.treenode._dist = subtree_stem_dist
    tree._update()
    return tree


# NEEDS WORK, not yet exposed to API.
# JUST USE ONE OF THE TREE MOVE METHODS, right?
# def move_clade(
#     tree: ToyTree,
#     idx0: int,
#     idx1: int,
#     height: Optional[float]=None,
#     name: str="",
#     shrink: bool=False,
#     inplace: bool=False,
# ):
#     r"""Move a clade from one part of the tree to another (SPR).

#     Splits a branch spanning from node idx1 (Y) to its parent (Z)
#     to create a new ancestral node (X). The idx0 clade is detached
#     from the tree (D) and its parent is removed if it leaves only
#     one child (E). The detached clade is reattached to the new
#     ancestral node (D -> X) while maintaining the edge lengths of
#     the subtree. The length of the edge connecting idx0 to the new
#     node (D, X) is automatically set to maintain ultrametricity,
#     unless the subclade height is greater than the dist arg. This
#     will raise an error unless shrink=True, in which case the
#     subtree is scaled to half the dist height to fit.

#                           Z
#           Z              / \              Z
#          / \            E   \            / \
#         E   \          /     \          /   X --- auto-set dist
#        / \   \        C       Y        /   / \
#       D   \   \  -->            -->   /   /   D --- auto-set dist
#      / \   \   \          D          /   /   / \
#     A   B   C   Y        / \        A   Y   A   B --- maintained dist
#                         A   B

#     Note
#     ----
#     This operation is synonymous with a rooted subprune regrafting
#     (SPR) move. Internal nodes that leave no descendants (e.g., E)
#     from above are removed from the tree.

#     See Also
#     --------
#     `toytree.mod.move_spr`: Faster SPR move function, but without
#     arguments to modify edge lengths like in this function.

#     Parameters
#     ----------
#     tree: ToyTree
#         A tree object.
#     idx0: int
#         The idx label of the Node at the top of the clade that
#         will be pruned from the tree and re-attached elsewhere.
#     idx1: int
#         The idx label of the Node whose branch will be split to
#         create a new parent node of the re-attached clade.
#     height: float or None
#         The height at which to insert node idx0 above node idx1.
#         This value must be in the interval between the height of
#         idx1 and its parent (node.height, node.height + node.dist).
#         If None then the node will be inserted at the midpoint
#         along node idx1's edge.
#     name: str
#         A name string to apply to the newly created internal node.
#     shrink: bool
#         If shrink is True then the subtree edge lengths (dists)
#         will be scaled to allow the clade to be inserted anywhere
#         in the tree. If False a ToyTreeError is raised if the
#         subclade cannot be inserted below the dist value.

#     Returns
#     -------
#     ToyTree
#         A modified copy of the original tree is returned.
#     """
#     # TODO: check tree_move SPR code and use that?
#     # create a copy
#     tree = tree if inplace else tree.copy()

#     # get selected nodes (FIXME: use nas to allow names selections)
#     src = tree[idx0]
#     dest = tree[idx1]

#     # cannot move a clade to its own children in rooted move
#     assert idx0 != idx1, "idx0 must be different from idx1"
#     assert idx0 != tree.treenode, "src node cannot be root."
#     assert idx1 != tree.treenode, "dest node cannot be root."
#     assert dest not in src.get_descendants(), (
#         "dest node cannot be a descendant of src in a rooted SPR move."
#     )

#     # check the height arg
#     if height is not None:
#         assert dest.up.height >= height >= dest.height, (
#             f"height {height} does occur on the node {idx1}'s edge: "
#             f"({dest.height}-{dest.up.height})")

#     # get dist arg from height
#     if height is None:
#         dist = dest.dist / 2.
#     else:
#         dist = height - dest.height

#     # if the dest is the src's parent, then we only need to modify the
#     # dist of dest and return the tree.
#     if dest == src.up:
#         diff = dest.dist - dist
#         dest.dist = dist
#         for child in dest.children:
#             child.dist += diff
#         return tree

#     # create new internal node.
#     newnode = Node(name=str(name), dist=dest.dist - dist)

#     # detach the source clade.
#     ancestor = src.up
#     src = src.detach()

#     # remove the null node (preserving bls) and in case the null node
#     # is the root, reset the tree variable to a new TreeNode root.
#     if ancestor.is_root():
#         if dest.up == tree.treenode:
#             root = newnode
#         else:
#             root = [i for i in tree.treenode.children if i != ancestor][0]
#         tree.treenode.delete(True, True)
#     else:
#         root = tree.treenode
#     ancestor.delete(True, True)

#     # set src dist (optional allowing shrink to fit)
#     if src.height > dest.height + dist:
#         if not shrink:
#             raise ValueError(
#                 f"Clade {idx0} does not fit below clade {idx1}. "
#                 "Use shrink=True.\n"
#                 f"Details: node {idx0} height={src.height}; "
#                 f"node {idx1} height={dest.height + dist}; "
#                 f"dist={dist}; "
#                 f"Error b/c {src.height} > {dest.height} + {dist}")
#         orig = src.height + src.dist
#         scale = orig / (dest.height + dist)
#         for node in src.traverse():
#             node.dist /= scale
#     else:
#         src.dist = dest.height + dist - src.height

#     # set dest dist
#     dest.dist = dist

#     # connect newnode to its parent
#     dest_parent = dest.up
#     dest_parent.children.append(newnode)
#     dest_parent.children.remove(dest)

#     # connect newnode to its children
#     newnode.up = dest_parent
#     newnode.children = [src, dest]
#     src.up = newnode
#     dest.up = newnode

#     # re-toytree it from the root
#     tree = toytree.tree(root)

#     # TODO: add highlight boolean arg and color moved clade.
#     # tree.style.edge_colors = ['black'] * tree.nnodes
#     # for idx in tree.get_node_descendant_idxs(src)
#     return tree


def _resolve_nodes(
    node: Node,
    dist: float,
    support: float,
    rng: np.random.Generator,
    recursive: bool,
) -> Node:
    """Resolve multifurcating Nodes. Used in `resolve_polytomies`.

    Randomly choose left/right split among children.
    """
    if len(node.children) <= 2:
        return node.children

    # split the children into [left, (remaining)]
    child_idxs = range(len(node.children))
    idx = rng.choice(child_idxs)
    left = node.children[idx]
    remaining = [node.children[i] for i in child_idxs if i != idx]

    # create new right parent
    right = Node(dist=dist, support=support)

    # resolve this Node
    node._children = (left, right)
    left._up = node
    right._up = node

    # connect remaining as (bi-multi) of right
    for child in remaining:
        child._up = right
        right._add_child(child)

    # update children by recursively operating on right nodes
    if recursive:
        right._children = _resolve_nodes(right, dist, support, rng, recursive)
    return left, right


if __name__ == "__main__":
    import toytree

    t = toytree.rtree.unittree(16, treeheight=10)
    x = t.mod.prune("~r[1-4]$", inplace=True)
    x.treenode.draw_ascii()
    print(x.ntips)
