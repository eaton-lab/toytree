"""Parse extended Newick into a major tree and removed hybrid connections."""

from __future__ import annotations

import math
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path

from toytree.core import Node, ToyTree
from toytree.network.src._newick import normalize_network
from toytree.utils import ToytreeError

__all__ = ["AdmixtureEvent", "parse_network"]


@dataclass
class AdmixtureEvent:
    """A directed connection between two tree locations for drawing.

    ``src`` and ``dst`` are node indices, Nodes, or collections of tip names
    selecting an MRCA. Distances are measured from that node toward its parent;
    None selects the edge midpoint. Each event owns its style and metadata.
    Parser events record the removed edge's inheritance probability in
    ``meta['gamma']`` and its hybrid identifier in ``meta['label']``.
    """

    src: tuple[str, ...] | list[str] | int | Node
    dst: tuple[str, ...] | list[str] | int | Node
    src_dist: float | None = None
    dst_dist: float | None = None
    style: dict[str, object] = field(default_factory=dict)
    meta: dict[str, object] = field(default_factory=dict)


@dataclass(frozen=True)
class _Hybrid:
    """The two serialized occurrences of one biological hybrid node."""

    label: str
    definition: Node
    reference: Node
    definition_gamma: float
    reference_gamma: float


def _hybrids(tree, labels) -> list[_Hybrid]:
    """Restore names, pair occurrences, and validate inheritance weights."""
    grouped = {}
    for node in tree:
        record = labels.get(node.name)
        if record is not None:
            node.name = record.name
            if record.support is not None:
                node.support = record.support
            if record.hybrid:
                grouped.setdefault(record.hybrid, []).append((node, record.gamma))
        if not math.isfinite(node.dist) or node.dist < 0:
            raise ToytreeError("Network branch lengths must be finite and nonnegative.")
    hybrids = []
    for label, occurrences in grouped.items():
        if len(occurrences) != 2 or sum(not n.is_leaf() for n, _ in occurrences) != 1:
            raise ToytreeError(
                f"Hybrid #{label} must occur twice: once with children and once as a reference tip."
            )
        (definition, dg), (reference, rg) = sorted(
            occurrences, key=lambda x: x[0].is_leaf()
        )
        if definition.up is None:
            raise ToytreeError(f"Hybrid #{label} cannot be the network root.")
        if dg is None and rg is None:
            dg = rg = 0.5
        elif dg is None:
            dg = 1 - rg
        elif rg is None:
            rg = 1 - dg
        elif not math.isclose(dg + rg, 1.0, rel_tol=0, abs_tol=1e-8):
            raise ToytreeError(
                f"Inheritance probabilities for #{label} must sum to one."
            )
        hybrids.append(_Hybrid(label, definition, reference, dg, rg))
    return sorted(hybrids, key=lambda item: item.label)


def _validate_graph(tree: ToyTree, hybrids: list[_Hybrid]) -> None:
    """Check the merged directed graph, including edges later removed."""
    representative = {id(h.reference): id(h.definition) for h in hybrids}
    ids = {representative.get(id(n), id(n)) for n in tree}
    children = {key: set() for key in ids}
    indegree = dict.fromkeys(ids, 0)
    for node in tree:
        parent = representative.get(id(node), id(node))
        for child in node.children:
            target = representative.get(id(child), id(child))
            if target in children[parent]:
                raise ToytreeError("Hybrid parents must be distinct nodes.")
            children[parent].add(target)
            indegree[target] += 1
    queue = deque(key for key in ids if indegree[key] == 0)
    visited = 0
    while queue:
        key = queue.popleft()
        visited += 1
        for child in children[key]:
            indegree[child] -= 1
            if indegree[child] == 0:
                queue.append(child)
    if visited != len(ids):
        raise ToytreeError("Hybrid connections form a directed cycle.")


def _location(node: Node) -> tuple[tuple[str, ...], float]:
    """Express an exact retained node location through a tip-name MRCA."""
    distance = 0.0
    while len(node.children) == 1:
        node = node.children[0]
        distance += node.dist
    return tuple(node.get_leaf_names()), distance


def parse_network(
    newick: str | Path,
    keep_src_edges: bool = True,
) -> tuple[ToyTree, list[AdmixtureEvent]]:
    """Return a major tree and one drawing event per removed hybrid edge.

    Parameters
    ----------
    newick : str or Path
        One extended-Newick network or a UTF-8 file containing one network.
        A hybrid occurs twice, as an internal definition and a reference tip,
        with labels ending in #H plus an identifier (e.g. #H1). Optional edge
        fields are :length:support:gamma. Lengths must be finite and nonnegative;
        omitted lengths use the ordinary Newick default of 1. Quoted labels are
        literal names, and ordinary Newick metadata is preserved.
    keep_src_edges : bool, default=True
        Retain each removed edge as a marker tip named for its hybrid (H1,
        etc.), preserving its length for drawing. These are auxiliary tips,
        not sampled taxa. False removes these tips and locates each event at
        its donor parent; each donor must retain a biological descendant.

    Returns
    -------
    tuple[ToyTree, list[AdmixtureEvent]]
        The tree retains the incoming hybrid edge with greater gamma. A tie
        retains the edge at the internal definition. One missing gamma is the
        complement of the other; two missing values mean 0.5 each. Supplied
        pairs must sum to one within 1e-8. Event metadata contains label,
        gamma (the removed edge's probability), major_gamma, and minor_length.
        Events are ordered by hybrid identifier. Unary attachment nodes are
        retained so edge lengths and event locations remain explicit.

    Raises
    ------
    ToytreeError
        For malformed input, invalid weights, repeated/empty taxon names,
        marker-name collisions, hybrid multiplicity other than two, cycles,
        or a donor without retained descendants when keep_src_edges=False.
    TypeError
        For unsupported input types or a non-Boolean keep_src_edges.

    Notes
    -----
    This is a tree-plus-connections representation for visualization, not a
    general network object or a network inference method. The root stem follows
    the shared Newick parser's convention. Input files are never modified.
    """
    from toytree.io.src.trees.newick import parse_newick_string

    if not isinstance(keep_src_edges, bool):
        raise TypeError("keep_src_edges must be a bool.")
    normalized, labels = normalize_network(newick)
    tree = parse_newick_string(normalized, internal_labels="name")
    hybrids = _hybrids(tree, labels)
    references = {id(h.reference) for h in hybrids}
    names = [n.name for n in tree[: tree.ntips] if id(n) not in references]
    if any(not n for n in names) or len(set(names)) != len(names):
        raise ToytreeError("Network taxa must have unique nonempty names.")
    if keep_src_edges and set(names).intersection(h.label for h in hybrids):
        raise ToytreeError("Hybrid marker names collide with biological tip names.")
    if hybrids:
        _validate_graph(tree, hybrids)

    endpoints = []
    for hybrid in hybrids:
        major, minor = hybrid.definition, hybrid.reference
        mg, gamma = hybrid.definition_gamma, hybrid.reference_gamma
        if gamma > mg:
            # The occurrence carrying children is a serialization choice, not
            # evidence that its incoming edge is the major parent edge.
            major, minor = minor, major
            mg, gamma = gamma, mg
            for child in tuple(minor.children):
                minor._remove_child(child)
                major._add_child(child)
        major.name = hybrid.definition.name
        minor.name = hybrid.label
        endpoints.append((hybrid.label, minor, major, gamma, mg, minor.dist))

    # Resolve donors after every child transfer, including nested hybrids.
    endpoints = [
        (label, minor, major, minor.up, gamma, mg, length)
        for label, minor, major, gamma, mg, length in endpoints
    ]
    if not keep_src_edges:
        for _, minor, _, donor, *_ in endpoints:
            donor._remove_child(minor)
            minor._up = None
        if any(not donor.children for _, _, _, donor, *_ in endpoints):
            raise ToytreeError(
                "Each minor-edge parent must retain descendants when keep_src_edges=False; use True to retain marker edges."
            )
    tree._update()
    events = []
    for label, minor, major, donor, gamma, mg, length in endpoints:
        src, src_dist = _location(minor if keep_src_edges else donor)
        dst, dst_dist = _location(major)
        events.append(
            AdmixtureEvent(
                src,
                dst,
                src_dist,
                dst_dist,
                meta={
                    "label": label,
                    "gamma": gamma,
                    "major_gamma": mg,
                    "minor_length": length,
                },
            )
        )
    return tree, events
