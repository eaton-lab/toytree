#!/usr/bin/env python

r"""Class for rooting and unrooting of trees.

Rooting and unrooting trees turns out to be quite a bit more
complicated than you might expect. The difficult part is keeping
track of Node features that in practice are coded as attributes to
Nodes, but in reality are sometimes features of *edges*, such as
'support' or 'dist', and thus need to be re-assigned when an parent
child relationships change.

Re-rooting a rooted tree:
               o                            x
              / \                          / \
             1   2         root('n')      n   u
                / \          -->             / \
               .   u                        2   .
                  / \                      / \
                 .   n                    1   .

Rooting an unrooted tree:
                                            x
                                           / \
              _ 2 _        root('n')      n   u
             |  |  |         -->             / \
             1  .  u                        2   .
                  / \                      / \
                 .   n                    1   .

References
----------
- Czech, L., Huerta-Cepas, J. and Stamatakis, A. (2017) A critical
  review on the use of support values in tree viewers and
  bioinformatics toolkits. Molecular Biology and Evolution, 34,
  1535–1542. doi: 10.1093/molbev/msx055

Examples
--------
>>> # Test Case from Czech et al. 2017 (edge features)
>>> NEWICK = "((C,D)1,(A,(B,X)3)2,E)R;"
>>> tree = toytree.tree(NEWICK)
>>>
>>> # set a color feature to Nodes and 'ecolor' and 'ncolor'
>>> colors = {'1': 'red', '2': 'green', '3': 'orange'}
>>> tree.set_node_data("ecolor", colors, inplace=True)
>>> tree.set_node_data("ncolor", colors, inplace=True)
>>>
>>> # draw the trees
>>> kwargs = {
>>>     'layout': 'd',
>>>     'use_edge_lengths': False,
>>>     'node_sizes': 10,
>>>     'node_labels': 'name',
>>>     'node_labels_style': {
>>>         'font-size': 20,
>>>         'baseline-shift': 10,
>>>         '-toyplot-anchor-shift': 10,
>>>     }}
>>> tree.draw(
>>>     node_colors=tree.get_node_data('ncolor', missing='black'),
>>>     edge_colors=tree.get_node_data('ecolor', missing='black'),
>>>     **kwargs,
>>> )
>>>
>>> # re-root, treating 'ecolor' but not 'ncolor' as edge feat.
>>> rtree = tree.root("X", edge_features=["ecolor"])
>>> rtree.draw(
>>>     node_colors=rtree.get_node_data('ncolor', missing='black'),
>>>     edge_colors=rtree.get_node_data('ecolor', missing='black'),
>>>     **kwargs,
>>> );
"""

from typing import Optional, Sequence, Set, TypeVar, Union

import numpy as np

from toytree.core.apis import TreeModAPI, add_subpackage_method, add_toytree_method
from toytree.core.node import Node
from toytree.core.tree import ToyTree
from toytree.utils import NON_MONOPHYLETIC_OUTGROUP, ToytreeError

from ._rooting_validation import boolean
from ._rooting_validation import edge_features as validate_edges
from ._validation import atomic_edit

Query = TypeVar("Query", int, str, Node)

__all__ = ["root", "unroot"]


def _validate_rooting_lengths(tree, *, informative=False):
    """Validate a tree metric before any structural changes."""
    lengths = np.array([n.dist for n in tree if not n.is_root()], dtype=float)
    if not np.isfinite(lengths).all() or (lengths < 0).any():
        raise ToytreeError("Rooting requires finite, non-negative branch lengths.")
    if informative and (not lengths.size or not np.any(lengths > 0)):
        raise ToytreeError("All branch lengths are zero: no rooting information.")


def _checked_update(tree):
    tree._update()
    if any(not np.isfinite(node.height) for node in tree):
        raise ToytreeError("Root path lengths overflowed; rescale branch lengths.")


class Rooter:
    """Root ToyTree on Node query selection.

    See `toytree.mod.root` docstring for details. This class is for
    internal use, not user-facing.
    """

    def __init__(
        self,
        tree: ToyTree,
        *query: Query,
        root_dist: Optional[float] = None,
        edge_features: Optional[Sequence[str]] = None,
        inplace: bool = False,
    ):
        boolean(inplace, "inplace")
        self.tree = tree
        self.query = query
        self.root_dist = root_dist
        self.inplace = inplace
        self.node: Node = self._get_edge_to_split()
        """: The Node below the edge that will be split. Found from query."""
        self.edge_features: Set[str] = self._get_edge_features(edge_features)
        """: Features that should be re-polarized on rooting (e.g., support)"""

    def _get_edge_features(
        self, edge_features: Optional[Union[str, Sequence[str]]]
    ) -> Set[str]:
        """Return the features associated with edges instead of nodes.

        This requires dist and support to be edge features. It also adds
        any features in self.tree.edge_features, and also adds any that
        were entered as args to the Rooter class.
        """
        entered = validate_edges(self.tree, edge_features)
        return (self.tree.edge_features | entered | {"_dist", "support"}) - {"dist"}

    def _get_edge_to_split(self) -> Node:
        """Return the Node below new root edge from input query.

        Get MRCA Node of the input selection. If it is the root, then
        get the MRCA of the inverse selection. If that group is not
        monophyletic then raise exception for bad selection.
        """
        # get the query as Set[Node]; remove root if present; return if None
        nodes = set(self.tree.get_nodes(*self.query))
        nodes -= {self.tree.treenode}
        if not nodes:
            return self.tree.treenode

        # get only tips and get their mrca
        tips = set.union(*(set(i.get_leaves()) for i in nodes))
        mrca = self.tree.get_mrca_node(*nodes)

        # check monophyly of user query; try reciprocal tip set; then raise
        try:
            # the mrca clade may be non-monophyletic
            if not mrca.is_root():
                if any(node not in tips for node in mrca.iter_leaves()):
                    tips = str(sorted(i.name for i in tips))
                    raise ToytreeError(NON_MONOPHYLETIC_OUTGROUP.format(tips))

            # Try the reciprocal tip set when the MRCA is the current root.
            else:
                all_tips = set(self.tree[: self.tree.ntips])
                tips = all_tips - tips
                if not tips:
                    tips = all_tips
                mrca = self.tree.get_mrca_node(*tips)
                if any(node not in tips for node in mrca.iter_leaves()):
                    tips = str(sorted(i.name for i in tips))
                    raise ToytreeError(NON_MONOPHYLETIC_OUTGROUP.format(tips))
        except ToytreeError as exc:
            raise exc
        return mrca

    def run(self):
        """Return ToyTree rooted on the input selection."""
        # Reject invalid placements before changing pointers or edge data.
        _validate_rooting_lengths(self.tree)
        if self.root_dist is not None:
            if isinstance(self.root_dist, (bool, np.bool_)):
                raise ToytreeError("root_dist must be a finite, non-negative distance.")
            try:
                self.root_dist = float(self.root_dist)
            except (TypeError, ValueError) as exc:
                raise ToytreeError("root_dist must be a finite distance.") from exc
            length = self.node.dist
            if self.tree.is_rooted() and self.node.up is self.tree.treenode:
                length = sum(n.dist for n in self.tree.treenode.children)
            if not np.isfinite(self.root_dist) or not 0 <= self.root_dist <= length:
                raise ToytreeError(
                    f"root_dist must lie between 0 and the edge length ({length})."
                )

        if not self.tree.is_rooted() and self.node.is_root():
            raise ToytreeError(
                "Cannot root unrooted tree on the pseudo-root, it has no "
                "edge. Select a valid outgroup"
            )

        # get tree and node copies
        if not self.inplace:
            self.tree = self.tree.copy()
            self.node = self.tree[self.node.idx]

        self.tree.edge_features |= self.edge_features - {"_dist"}

        # tree is currently rooted, return it or unroot it.
        if self.tree.is_rooted():
            # return same if rooting on current rooting.
            if self.tree.treenode in [self.node, self.node.up]:
                if self.node.up is self.tree.treenode and self.root_dist is not None:
                    other = next(
                        n for n in self.tree.treenode.children if n is not self.node
                    )
                    total = self.node.dist + other.dist
                    self.node._dist = self.root_dist
                    other._dist = total - self.root_dist
                    _checked_update(self.tree)
                return self.tree
            _unroot(self.tree, inplace=True)

        self._insert_root_node()
        _checked_update(self.tree)
        return self.tree

    def _insert_root_node(self):
        r"""Insert a new node to break an edge to create root.

        When inserting a new Node it is given nan support value.

        Important Nodes are:
            - oldroot: o
            - oldroot.children: 1,2
            - node: n
            - node.up: u
            - newroot: x

                   o                         x         polar = [u, 2]
                  / \                       / \        flip = [1]
                 1   2       root('n')     n   u
                    / \         -->           / \
                   .   u                     2   .
                      / x                   / \
                     .   n                 1   .

        oldroot is removed, newroot is created. All Nodes that are
        ancestors of u on the original tree are re-polarized.
        """
        # create Node to insert, select edge to insert to, and store its dist
        newroot = Node(name="root", support=np.nan, dist=0.0)
        edge = (self.node, self.node._up)
        odist = float(edge[0]._dist)

        # get path from selected node to the treenode, and the edge features
        path = (self.node,) + self.node.get_ancestors()

        # cache the edge feature data
        absent = object()
        feats = {
            n: {i: getattr(n, i, absent) for i in self.edge_features} for n in path
        }

        # iterate along path re-polarizing edge feature data
        for idx in range(1, len(path)):
            node = path[idx]
            if not idx:
                continue

            # make this node's orig child (on path) its parent
            _child = path[idx - 1]
            node._up = _child
            node._remove_child(_child)

            # if this node was treenode inherit former (on path) child's edge feats
            if node != path[-1]:
                node._add_child(path[idx + 1])

            # set former child's edge features to this node
            giver = path[idx - 1]
            for fname in self.edge_features:
                value = feats[giver][fname]
                if value is not absent:
                    setattr(node, fname, value)
                else:
                    if hasattr(node, fname):
                        delattr(node, fname)

        # set node and its parent as sisters, and children of newroot.
        newroot._children = edge  # n -> x, u -> x
        edge[0]._up = newroot
        edge[1]._up = newroot

        # position of newroot on edge, None=midpoint, ...
        if self.root_dist is None:
            edge[0]._dist = odist / 2.0
            edge[1]._dist = odist / 2.0
        else:
            # logger.debug(f"sumdist={odist}, root_dist={self.root_dist}")
            if self.root_dist > odist:
                raise ValueError(
                    "`root_dist` arg (placement of root node on existing edge) "
                    f"cannot be greater than length of the edge: {odist}."
                )
            edge[0]._dist = self.root_dist
            edge[1]._dist = odist - self.root_dist

        # The caller performs the checked refresh after root insertion.
        self.tree.treenode = newroot
        return self.tree


@add_toytree_method(ToyTree)
@add_subpackage_method(TreeModAPI)
@atomic_edit(refresh=False)
def root(
    tree: ToyTree,
    *query: Query,
    root_dist: Optional[float] = None,
    edge_features: Optional[Sequence[str]] = None,
    inplace: bool = False,
) -> ToyTree:
    r"""Return a ToyTree rooted on the edge above selected Node query.

    Manually root a tree on an outgrup by splitting an edge to insert
    a new root Node. The root Node is named "root" and has a np.nan
    support value and dist=0 unless otherwise set.

    Example of rooting an unrooted tree:
                                                x
                                               / \
                  _ 2 _        root('n')      n   u
                 |  |  |         -->             / \
                 1  .  u                        2   .
                      / \                      / \
                     .   n                    1   .

    Example of re-rooting a rooted tree:
                   x                            x
                  / \                          / \
                 1   2         root('n')      n   u
                    / \          -->             / \
                   .   u                        2   .
                      / \                      / \
                     .   n                    1   .

    Parameters
    ----------
    tree: ToyTree
        A rooted or unrooted ToyTree to (re-)root.
    *query: str, int, or Node
        One or more Node selectors, which can be Node objects, names,
        or int idx labels. If multiple are entered the MRCA node will
        be used as the base of the edge to split.
    root_dist: None or float
        The length (dist) along the root edge above the Node query
        where the new root edge should be placed. Default is None
        which places a new root at the midpoint of the edge and retains
        an existing root on the selected split. Explicit distances must
        be finite and between zero and the full selected edge length.
    edge_features: Sequence[str]
        One or more Node features that should be treated as a feature
        of its edge, not the Node itself. On rooting, edge features
        are re-polarized, to apply to the correct Node. The 'dist'
        and 'support' features are always treated as edge features.
        Add additional edge features here. See docs for example.
    inplace: bool
        If True the original tree is modified and returned, otherwise
        a modified copy is returned.

    See Also
    --------
    - toytree.mod.root_on_midpoint
    - toytree.mod.root_on_minimal_ancestor_deviation

    Examples
    --------
    >>> tree = toytree.rtree.unittree(ntips=10, seed=123)
    >>> t1 = tree.root("r8", "r9")
    >>> t2 = tree.root("r8", "r9", root_dist=0.3)
    >>> toytree.mtree([t1, t2]).draw();
    """
    kwargs = dict(inplace=inplace, root_dist=root_dist, edge_features=edge_features)
    return Rooter(tree, *query, **kwargs).run()


@add_toytree_method(ToyTree)
@add_subpackage_method(TreeModAPI)
def unroot(tree: ToyTree, inplace: bool = False) -> ToyTree:
    """Return an unrooted tree by collapsing the root split.

    This will convert a binary split into a multifurcation with three
    or more children. This decreases the number of Nodes by one.

    Note
    ----
    Unrooting preserves tip-to-tip distances and unrooted splits. The
    two basal lengths are combined. The root position and arbitrary
    metadata on the removed root node are not retained. Registered edge
    features follow their splits; conflicting basal annotations cannot
    both describe the single remaining edge.

    Parameters
    ----------
    inplace: bool
        If True modify and return original tree, else return a copy.
    """
    boolean(inplace, "inplace")
    _validate_rooting_lengths(tree)
    if not tree.is_rooted():
        return tree if inplace else tree.copy()
    return _atomic_unroot(tree, inplace=inplace)


@atomic_edit(refresh=False)
def _atomic_unroot(tree, inplace=False):
    return _unroot(tree, inplace=inplace)


def _unroot(tree, inplace=False):
    """Unroot an owned work tree; public entrypoint commits atomically."""
    boolean(inplace, "inplace")
    _validate_rooting_lengths(tree)
    # Copy semantics also apply when there is no root to remove.
    if not tree.is_rooted():
        return tree if inplace else tree.copy()

    # get tree or copy to return
    tree = tree if inplace else tree.copy()
    rootnode = tree.treenode

    # just return current tree if the rootnode node is not binary
    if len(rootnode.children) != 2:
        return tree

    # find a child with children, checking first left then right.
    if not rootnode.children[0].is_leaf():
        newroot = rootnode.children[0]
        ochild = rootnode.children[1]
    elif not rootnode.children[1].is_leaf():
        newroot = rootnode.children[1]
        ochild = rootnode.children[0]
    else:
        raise ToytreeError("Cannot unroot a tree with only two leaves")

    total = ochild.dist + newroot.dist
    if not np.isfinite(total):
        raise ToytreeError("Basal edge lengths overflowed; rescale branch lengths.")

    # child becomes ochild's new parent
    ochild._up = newroot
    newroot._children += (ochild,)

    # other child's dist extends to include child->oldrootnode dist
    ochild._dist = total
    newroot._dist = 0.0

    # ochild->child edge inherits features from child->oldrootnode edge
    for feature in tree.edge_features - {"dist", "_dist"}:
        value = getattr(newroot, feature, None)
        # Missing support falls back to the other basal edge. For custom
        # data, explicit null/NaN is a stored value, distinct from absence.
        missing_support = feature == "support" and (
            value is None
            or (isinstance(value, (float, np.floating)) and np.isnan(value))
        )
        if hasattr(newroot, feature) and not missing_support:
            setattr(ochild, feature, value)
        if feature == "support":
            newroot.support = np.nan
        elif hasattr(newroot, feature):
            delattr(newroot, feature)

    # make child the new rootnode and remove old rootnode
    newroot._up = None

    tree.treenode = newroot
    del rootnode

    # update idxs and return
    _checked_update(tree)
    return tree


if __name__ == "__main__":
    # Example test: start with a simple balanced tree.
    import toytree

    toytree.set_log_level("DEBUG")

    tre = toytree.rtree.unittree(8, seed=123).unroot()
    tre.set_node_data("X", tre.get_node_data("idx"), inplace=True)
    tre.set_node_data("Y", tre.get_node_data("idx"), inplace=True)
    tre.treenode.X = np.nan
    tre.edge_features |= {"X"}
    c, a, m = tre.draw(ts="s")

    rtre = tre.root("r0")
    c, a, m = rtre.draw(ts="s")

    print(tre.get_node_data())
    print(rtre.get_node_data())
