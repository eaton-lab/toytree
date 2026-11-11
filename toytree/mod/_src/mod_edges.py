#!/usr/bin/env python

"""Tree edge modification functions.

Tree edge modification functions set new 'dist' values to one or more
Nodes in a ToyTree.

Note
----
All 'edge' functions in `mod` are written so that the returned ToyTrees
are ready to be plotted. This means they update the cached heights
(Node._height attributes). These functions do not change the topology,
so idx values and x positions do not need to be updated.
"""

from typing import Dict, Optional, TypeVar

import numpy as np

from toytree import Node
from toytree.core.apis import TreeModAPI, add_subpackage_method
from toytree.mod._src._validation import finite_nonnegative, valid_lengths
from toytree.utils import ToytreeError

ToyTree = TypeVar("ToyTree")
Query = TypeVar("Query", str, int, Node)


__all__ = [
    "edges_scale_to_root_height",
    "edges_slider",
    "edges_multiplier",
    "edges_extend_tips_to_align",
    "edges_set_node_heights",
]


@add_subpackage_method(TreeModAPI)
def edges_scale_to_root_height(
    tree: ToyTree,
    treeheight: float = 1.0,
    include_stem: bool = False,
    inplace: bool = False,
) -> ToyTree:
    """Return ToyTree rescaled to a specific total tree height.

    Edge lengths (Node dist values) are all multiplied by a constant
    factor to make the root Node height align at treeheight. By
    default tree is scaled to the root crown height, but stem height
    can also be specified.

    Parameters
    ----------
    treeheight: float
        Total tree height to scale tree to.
    include_stem: bool
        If True then the stem height is set instead of crown height.
    inplace: bool
        If True the tree is modified, else a copy is returned.

    Example
    -------
    >>> tree = toytree.rtree.unittree(10, seed=123)
    >>> tree = tree.mod.edges_scale_to_root_height(1000)
    >>> tree.draw(scale_bar=True);
    """
    valid_lengths(tree)
    tree = tree if inplace else tree.copy()

    treeheight = finite_nonnegative(treeheight, "treeheight")

    # get total tree height
    height = (
        tree.treenode.height + tree.treenode.dist
        if include_stem
        else tree.treenode.height
    )

    if height <= 0:
        raise ToytreeError("Cannot scale a tree with zero total height.")
    ratio = treeheight / height
    if not np.isfinite(ratio) or not np.isfinite([n.dist * ratio for n in tree]).all():
        raise ToytreeError("Scaled branch lengths overflow; reduce treeheight.")

    # scale Nodes using cached Nodes, no ._update call necessary.
    for idx in range(tree.nnodes):
        tree[idx]._height *= ratio
        tree[idx]._dist *= ratio
    return tree


@add_subpackage_method(TreeModAPI)
def edges_slider(
    tree: ToyTree,
    # query: Query = None,
    prop: float = 0.999,
    seed: Optional[int] = None,
    inplace: bool = False,
    root: bool = False,
) -> ToyTree:
    """Return ToyTree with node heights randomly shifted within bounds.

    Internal heights are sampled uniformly within a fraction of their
    feasible neighboring bounds. A seeded draw chooses preorder or
    postorder traversal.
    Root and tip heights are fixed, only internal node heights change.

    Parameters
    ----------
    prop: float
        The proportion or percentile of the edge bounds from which
        to sample new heights from.
    seed: int
        Random number generator seed used to sample new heights.
    inplace: bool
        Transform tree in place and return it, or return a copy.
    """
    valid_lengths(tree)
    tree = tree if inplace else tree.copy()
    rng = np.random.default_rng(seed)

    prop = finite_nonnegative(prop, "prop", positive=True)
    if prop >= 1:
        raise ToytreeError("prop must be strictly between zero and one.")
    if root:
        raise ToytreeError("root=True is not supported; root height remains fixed.")

    # randomly sample the traversal direction
    order = rng.choice(["postorder", "preorder"])

    # traverse tree sampling new heights within constrained ranges
    for node in tree.traverse(order):
        # slide internal Nodes
        if (not node.is_root()) and (not node.is_leaf()):
            # the closest child to me
            min_child_dist = min([i.dist for i in node.children])

            # prop distance down toward child
            minh = node._height - (min_child_dist * prop)

            # prop towards parent
            maxh = node._height + (node.dist * prop)

            # node.height
            newheight = rng.uniform(minh, maxh)

            # how much lower am i?
            delta = newheight - node._height

            # edges from children to reach me
            for child in node.children:
                child._dist += delta

            # slide self to match
            node._dist -= delta
            node._height = newheight
    return tree


@add_subpackage_method(TreeModAPI)
def edges_multiplier(
    tree: ToyTree, alpha: float = 3.0, inplace: bool = False, seed: Optional[int] = None
) -> ToyTree:
    """Return ToyTree w/ all Nodes scaled by a random constant.

    All distances and heights are multiplied by one dimensionless
    Gamma(shape=alpha, scale=1/alpha) draw. Its mean is one and its
    variance is 1/alpha, so expected tree height is unchanged.

    Parameters
    ----------
    alpha: float
        Positive Gamma shape. Larger values produce smaller perturbations.
    inplace: bool
        Transform tree in place and return it, or return a copy.
    seed: int or None or RNG
        Random number generator seed used to sample new heights.
    """
    valid_lengths(tree)
    tree = tree if inplace else tree.copy()
    alpha = finite_nonnegative(alpha, "alpha", positive=True)
    multiplier = np.random.default_rng(seed).gamma(shape=alpha, scale=1.0 / alpha)
    if (
        not np.isfinite(multiplier)
        or not np.isfinite([n.dist * multiplier for n in tree]).all()
    ):
        raise ToytreeError("Sampled branch lengths overflow; use a larger alpha.")
    for node in tree:
        node._dist = node._dist * multiplier
        node._height = node._height * multiplier
    # Note: ToyTree._update call is not needed here.
    return tree


@add_subpackage_method(TreeModAPI)
def edges_extend_tips_to_align(
    tree: ToyTree,
    inplace: bool = False,
) -> ToyTree:
    """Align tips by extending terminal edges to the farthest root-to-tip distance.

    This geometric transformation does not estimate evolutionary dates.
    Internal edges, topology, tip order, features, and the root stem are
    retained. A single-tip tree is unchanged. Finite, nonnegative branch
    lengths and finite path sums are required; overflow is rejected before
    mutation, including when ``inplace=True``. Otherwise return a copy.

    See Also
    --------
    edges_make_ultrametric : Fit node ages under an explicit clock model.
    """
    if not isinstance(inplace, (bool, np.bool_)):
        raise ToytreeError("inplace must be a boolean.")
    valid_lengths(tree)
    depths = {tree.treenode: 0.0}
    for node in tree.treenode.traverse("preorder"):
        for child in node.children:
            depth = depths[node] + child.dist
            if not np.isfinite(depth):
                raise ToytreeError("Root-to-tip path lengths overflow.")
            depths[child] = depth
    maximum = max(depths[node] for node in tree[: tree.ntips])
    extensions = [maximum - depths[node] for node in tree[: tree.ntips]]
    lengths = [node.dist + extra for node, extra in zip(tree[: tree.ntips], extensions)]
    if not np.isfinite(lengths).all():
        raise ToytreeError("Extended tip lengths overflow.")
    tree = tree if inplace else tree.copy()
    for node, length in zip(tree[: tree.ntips], lengths):
        node._dist = length
    tree._update()
    return tree


@add_subpackage_method(TreeModAPI)
def edges_set_node_heights(
    tree: ToyTree,
    data: Dict[Query, float],
    inplace: bool = False,
) -> ToyTree:
    """Return a ToyTree with one or more Node heights set explicitly.

    Enter a dictionary mapping node idx to heights. Node idxs that
    are not included as keys will remain at there existing height, but
    their dist values may be changed to modify the heights of other
    Nodes, since height is an emergent property of the dist values of
    many connected Nodes.

    Parameters
    ----------
    data: Dict[Query, float]
        A dictionary mapping a Node query (Node, Node idx label, or Node
        name) to a float value for the new height of that Node.
    inplace: bool
        Tree is modified in place or returned as a copy.

    Examples
    --------
    >>> tre = toytree.rtree.unitree(10)
    >>> tre = tre.mod.edges_set_node_heights({10: 55, 11: 60, 12: 100})
    """
    valid_lengths(tree)
    mapping = {node.idx: node.height for node in tree}
    selected = set()
    for query, value in data.items():
        nodes = tree.get_nodes(query)
        if len(nodes) != 1:
            raise ToytreeError("Each height selector must identify exactly one node.")
        idx = nodes[0].idx
        if idx in selected:
            raise ToytreeError("Height selectors overlap on the same node.")
        selected.add(idx)
        mapping[idx] = finite_nonnegative(value, "height")
    for node in tree:
        if node.up and mapping[node.up.idx] < mapping[node.idx]:
            raise ToytreeError("A parent height cannot be below its child height.")
    if min(mapping[n.idx] for n in tree[: tree.ntips]) != 0:
        raise ToytreeError(
            "At least one tip height must remain zero to define the height origin."
        )
    tree = tree if inplace else tree.copy()
    for node in tree:
        node._height = mapping[node.idx]
        if node.up:
            node._dist = mapping[node.up.idx] - mapping[node.idx]
    return tree


if __name__ == "__main__":
    import toytree

    TREE = toytree.rtree.random_topology(ntips=6)
    TREE = toytree.rtree.unittree(ntips=6, treeheight=100, seed=123)

    NEW_HEIGHTS = {
        10: 200,
        9: 10,
        8: 150,
        7: 130,
        6: 80,
    }

    print(edges_scale_to_root_height(TREE, 100, False, False).get_node_data())
    print(edges_slider(TREE, 0.5).get_node_data())
    print(edges_multiplier(TREE, alpha=0.5).get_node_data())
    print(edges_extend_tips_to_align(TREE).get_node_data())
    print(edges_set_node_heights(TREE, NEW_HEIGHTS).get_node_data())
