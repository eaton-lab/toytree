"""Observable unrooted edge groups shared by branch-length fitters."""


def edge_groups(tree, labels):
    """Group incoming edges by tip split; retain stems as unobservable."""
    bits = {name: 1 << i for i, name in enumerate(labels)}
    universe = (1 << len(labels)) - 1
    masks, groups, unfitted = {}, {}, []
    for node in tree:
        mask = bits[node.name] if node.is_leaf() else 0
        for child in node.children:
            mask |= masks[child.idx]
        masks[node.idx] = mask
        if node.up is None or mask == universe:
            unfitted.append(node.idx)
        else:
            groups.setdefault(min(mask, universe ^ mask), []).append(node.idx)
    return list(sorted(groups.items())), unfitted
