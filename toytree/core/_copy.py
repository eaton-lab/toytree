"""Depth-safe structural copying, with one memo for all user feature data."""

from copy import deepcopy

_ATOMIC = {str, int, float, bool, bytes, complex, type(None)}


def _copy_state(source, target, memo, exclude=()):
    """Copy instance dictionaries and subclass slots without running constructors."""
    if hasattr(source, "__dict__"):
        state = source.__dict__
        memo[id(state)] = target.__dict__
        for key, value in state.items():
            if key not in exclude:
                target.__dict__[key] = (
                    value if type(value) in _ATOMIC else deepcopy(value, memo)
                )
    for cls in type(source).__mro__:
        slots = cls.__dict__.get("__slots__", ())
        if isinstance(slots, str):
            slots = (slots,)
        for key in slots:
            if key.startswith("__") and not key.endswith("__"):
                key = f'_{cls.__name__.lstrip("_")}{key}'
            if (
                key not in ("__dict__", "__weakref__")
                and key not in exclude
                and hasattr(source, key)
            ):
                setattr(target, key, deepcopy(getattr(source, key), memo))


def copy_node_graph(node, memo, detach=False):
    """Preallocate connected nodes before copying pointers or arbitrary features."""
    if id(node) in memo:
        return memo[id(node)]
    pending = [node]
    originals = []
    while pending:
        current = pending.pop()
        if id(current) in memo:
            continue
        clone = object.__new__(type(current))
        memo[id(current)] = clone
        # Register dictionaries before any feature can refer to another node's state.
        memo[id(current.__dict__)] = clone.__dict__
        originals.append(current)
        pending.extend(current._children)
        if current._up is not None and not (detach and current is node):
            pending.append(current._up)
    for current in originals:
        clone = memo[id(current)]
        clone._up = (
            None
            if (detach and current is node) or current._up is None
            else memo[id(current._up)]
        )
        clone._children = tuple(memo[id(child)] for child in current._children)
        memo[id(current._children)] = clone._children
    for current in originals:
        _copy_state(current, memo[id(current)], memo, ("_up", "_children"))
    return memo[id(node)]


def copy_tree(tree, memo):
    """Copy structural nodes first; preserve cached indices and API ownership."""
    if id(tree) in memo:
        return memo[id(tree)]
    clone = object.__new__(type(tree))
    memo[id(tree)] = clone
    memo[id(tree.__dict__)] = clone.__dict__
    copy_node_graph(tree.treenode, memo)
    _copy_state(tree, clone, memo)
    return clone
