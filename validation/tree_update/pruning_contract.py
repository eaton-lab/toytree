"""Independent pruning oracle for the ordered, atomic-edit contract.

The historical reference remains frozen for performance comparisons. This oracle
constructs the induced ancestor-path graph from scratch: it neither deletes nor
promotes nodes and does not call the production pruning implementation.
"""

from toytree import Node, ToyTree


def ordered_prune(
    tree, *query, preserve_dists=True, require_root=False, include_stem=False
):
    """Build the minimal ordered tree connecting selected nodes independently."""
    selected = tree.get_nodes(*query)
    paths = []
    for node in selected:
        path = [node]
        while path[-1].up is not None:
            path.append(path[-1].up)
        paths.append(path)
    common = set.intersection(*(set(path) for path in paths))
    root = tree.treenode if require_root else next(n for n in paths[0] if n in common)
    # The union of paths to the retained root defines the induced subgraph.
    connected = set()
    for path in paths:
        connected.update(path[: path.index(root) + 1])
    retained = (
        set(selected)
        | {root}
        | {
            node
            for node in connected
            if sum(child in connected for child in node.children) > 1
        }
    )
    copies = {node: Node(name=node.name, dist=node.dist) for node in retained}
    # Original preorder, rather than deletion order, fixes sibling positions.
    for node in tree.treenode.traverse("preorder"):
        if node not in retained or node is root:
            continue
        parent = node.up
        length = float(node.dist)
        while parent not in retained:
            if preserve_dists:
                length += float(parent.dist)
            parent = parent.up
        child = copies[node]
        child._dist = length
        child._up = copies[parent]
        copies[parent]._children += (child,)
    copies[root]._dist = root.dist if include_stem else 0.0
    return ToyTree(copies[root])
