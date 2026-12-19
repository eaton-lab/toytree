"""Private stable-ID topology storage for reversible likelihood-search proposals."""

from contextlib import contextmanager
from dataclasses import dataclass

import numpy as np

from toytree import Node, ToyTree
from toytree.core._copy import _copy_state
from toytree.utils import ToytreeError


@dataclass(frozen=True)
class NNIProposal:
    """Describe a five-edge interchange in one version of one search state."""

    owner: object
    version: int
    u: int
    v: int
    clades: tuple
    order: tuple


class NNIState:
    """Own adjacency/length arrays; never mutate the supplied ToyTree.

    IDs remain stable during a trial. No Node, copy, or global tree update is
    needed until materialization. A trial restores arrays and version in finally;
    committing or changing lengths invalidates proposals from older versions.
    """

    def __init__(self, tree):
        self.source = tree
        self.nodes = tuple(tree)
        self.root = tree.treenode.idx
        self.version = 0
        self._trial = False
        degree = [len(n.children) + int(n.up is not None) for n in tree]
        width = max(degree, default=0)
        self._adjacency = np.full((tree.nnodes, width), -1, dtype=np.int64)
        self._lengths = np.zeros((tree.nnodes, width), dtype=float)
        self._degree = np.zeros(tree.nnodes, dtype=np.int64)
        # Match the old graph's insertion order, including floating-point product
        # order in directional messages. Sorting is reserved for proposal order.
        for node in self.nodes[:-1]:
            parent = node.up
            if parent is None or self.nodes[parent.idx] is not parent:
                raise ToytreeError("Invalid parent link in NNI search tree.")
            self._append(node.idx, parent.idx, node.dist)
            self._append(parent.idx, node.idx, node.dist)

    def _append(self, u, v, length):
        slot = self._degree[u]
        self._adjacency[u, slot] = v
        self._lengths[u, slot] = length
        self._degree[u] += 1

    def neighbors(self, node):
        """Return neighbors in stable insertion order."""
        result = self._adjacency[node, : self._degree[node]].view()
        result.flags.writeable = False
        return result

    def edges(self, node):
        """Iterate neighboring IDs and lengths without allocating a dictionary."""
        for pos in range(self._degree[node]):
            yield int(self._adjacency[node, pos]), float(self._lengths[node, pos])

    def _slot(self, u, v):
        if not (0 <= u < len(self.nodes) and 0 <= v < len(self.nodes)):
            raise ToytreeError("NNI endpoint is outside the search state.")
        for pos in range(self._degree[u]):
            if self._adjacency[u, pos] == v:
                return pos
        raise ToytreeError("NNI search edge is absent.")

    def length(self, u, v):
        """Read a length by stable endpoint IDs."""
        return self._lengths[u, self._slot(u, v)]

    def proposal(self, u, v, clades, order):
        """Bind a validated local descriptor to the current state version."""
        if self._trial:
            raise ToytreeError("Cannot create proposals inside an active NNI trial.")
        if len(clades) != 4 or any(
            not isinstance(i, (int, np.integer))
            or isinstance(i, (bool, np.bool_))
            or not 0 <= i < len(self.nodes)
            for i in (u, v, *clades)
        ):
            raise ToytreeError("Invalid NNI proposal endpoints.")
        if (
            self._degree[u] != 3
            or self._degree[v] != 3
            or set(self.neighbors(u)) != {v, *clades[:2]}
            or set(self.neighbors(v)) != {u, *clades[2:]}
            or tuple(sorted(order)) != (0, 1, 2, 3)
            or len(set(clades)) != 4
        ):
            raise ToytreeError("Invalid NNI proposal endpoints.")
        return NNIProposal(self, self.version, u, v, tuple(clades), tuple(order))

    def proposals(self):
        """Yield the historical sorted internal-edge and alternative order."""
        for u in range(len(self.nodes)):
            if self._degree[u] != 3:
                continue
            for v in sorted(self.neighbors(u)):
                if v <= u or self._degree[v] != 3:
                    continue
                a, b = sorted(i for i in self.neighbors(u) if i != v)
                c, d = sorted(i for i in self.neighbors(v) if i != u)
                for order in ((0, 2, 1, 3), (0, 3, 2, 1)):
                    yield self.proposal(u, int(v), (a, b, c, d), order)

    def set_length(self, u, v, length):
        """Change one stored edge and invalidate all earlier proposals/caches."""
        if self._trial:
            raise ToytreeError("Cannot change lengths inside an active NNI trial.")
        if not np.isfinite(length) or length < 0:
            raise ToytreeError("NNI lengths must be finite and nonnegative.")
        a, b = self._slot(u, v), self._slot(v, u)
        self._lengths[u, a] = self._lengths[v, b] = length
        self.version += 1

    @contextmanager
    def trial(self, proposal, lengths, *, commit=False):
        """Apply a proposal, restoring all six rows on rejection or exception."""
        if (
            self._trial
            or not isinstance(proposal, NNIProposal)
            or proposal.owner is not self
            or proposal.version != self.version
        ):
            raise ToytreeError("Foreign, stale, or nested NNI proposal.")
        # Descriptors are private, but verify their constant-size neighborhood
        # before any mutation, including manually constructed descriptors.
        self.proposal(proposal.u, proposal.v, proposal.clades, proposal.order)
        values = np.asarray(lengths, dtype=float)
        if values.shape != (5,) or not np.isfinite(values).all() or (values < 0).any():
            raise ToytreeError("NNI requires five finite nonnegative lengths.")
        u, v = proposal.u, proposal.v
        indices = np.array([u, v, *proposal.clades], dtype=np.int64)
        adjacency = self._adjacency[indices].copy()
        old_lengths = self._lengths[indices].copy()
        version = self.version
        self._trial = True
        successful = False
        try:
            # Both centers retain degree three; each component keeps its own
            # length even when it changes attachment point.
            for center, positions, other in ((u, (0, 1), v), (v, (2, 3), u)):
                self._adjacency[center, :3] = [
                    other,
                    *[proposal.clades[proposal.order[p]] for p in positions],
                ]
                self._lengths[center, :3] = [
                    values[4],
                    *[values[proposal.order[p]] for p in positions],
                ]
                for pos in positions:
                    component = proposal.order[pos]
                    child = proposal.clades[component]
                    old_parent = u if component < 2 else v
                    slot = self._slot(child, old_parent)
                    self._adjacency[child, slot] = center
                    self._lengths[child, slot] = values[component]
            self.version += 1
            yield self
            successful = True
        finally:
            if not commit or not successful:
                self._adjacency[indices] = adjacency
                self._lengths[indices] = old_lengths
                self.version = version
            self._trial = False

    @contextmanager
    def trial_batch(self, moves, *, commit=False, shared_flanks=False):
        """Apply disjoint neighborhoods, restoring state unless committed successfully.

        Default compatibility forbids shared adjacency rows. With shared_flanks,
        only outer nodes may overlap: neither move's center may occur anywhere
        in another neighborhood. These moves edit distinct slots at shared outer
        nodes and commute; joint likelihoods still need explicit evaluation.
        Disjoint topology edits need not have additive likelihoods.
        All descriptors refer to the initial version, and all are validated
        before mutation. Materialization inside the transaction is independent.
        """
        if self._trial or not moves:
            raise ToytreeError("Empty or nested NNI batch.")
        touched, centers = set(), set()
        checked = []
        for proposal, lengths in moves:
            if (
                not isinstance(proposal, NNIProposal)
                or proposal.owner is not self
                or proposal.version != self.version
            ):
                raise ToytreeError("Foreign or stale NNI batch proposal.")
            self.proposal(proposal.u, proposal.v, proposal.clades, proposal.order)
            nodes = {proposal.u, proposal.v, *proposal.clades}
            central = {proposal.u, proposal.v}
            if nodes & touched and (
                not shared_flanks or central & touched or nodes & centers
            ):
                raise ToytreeError("Overlapping NNI batch neighborhoods.")
            touched.update(nodes)
            centers.update(central)
            values = np.asarray(lengths, dtype=float).copy()
            if (
                values.shape != (5,)
                or not np.isfinite(values).all()
                or (values < 0).any()
            ):
                raise ToytreeError("NNI requires five finite nonnegative lengths.")
            checked.append((proposal, values))
        indices = np.array(sorted(touched), dtype=np.int64)
        adjacency = self._adjacency[indices].copy()
        lengths = self._lengths[indices].copy()
        version = self.version
        successful = False
        try:
            for proposal, values in checked:
                # Earlier disjoint edits cannot change this neighborhood.
                current = self.proposal(
                    proposal.u, proposal.v, proposal.clades, proposal.order
                )
                with self.trial(current, values, commit=True):
                    pass
            self._trial = True
            yield self
            successful = True
        finally:
            if not commit or not successful:
                self._adjacency[indices] = adjacency
                self._lengths[indices] = lengths
                self.version = version
            self._trial = False

    def materialize(self):
        """Construct an independent tree once at a verification/output boundary.

        Internal metadata is deliberately reset, as in sequence search. Tip
        features are deep-copied together, preserving aliases and references to
        the corresponding output nodes. Only the final ToyTree runs _update.
        """
        nodes = [Node() for _ in self.nodes]
        for original in self.nodes:
            if original.is_leaf() and type(original) is not Node:
                nodes[original.idx] = object.__new__(type(original))
                Node.__init__(nodes[original.idx])
        pending = [(self.root, -1)]
        visited = set()
        while pending:
            idx, parent = pending.pop()
            if idx in visited:
                raise ToytreeError("Cycle in NNI search state.")
            visited.add(idx)
            for child in sorted(self.neighbors(idx)):
                if child != parent:
                    nodes[idx]._add_child(nodes[child])
                    nodes[child]._dist = float(self.length(idx, child))
                    pending.append((int(child), idx))
        if len(visited) != len(nodes):
            raise ToytreeError("Disconnected NNI search state.")
        result = ToyTree(nodes[self.root])
        memo = {id(self.source): result, id(self.source.__dict__): result.__dict__}
        for original, node in zip(self.nodes, nodes):
            memo[id(original)] = node
            memo[id(original.__dict__)] = node.__dict__
        for original, node in zip(self.nodes, nodes):
            if original.is_leaf():
                _copy_state(
                    original,
                    node,
                    memo,
                    ("_up", "_children", "_idx", "_height", "_x", "_dist"),
                )
        return result
