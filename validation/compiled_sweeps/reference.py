"""Optional fixed-model coordinate candidate; public fitting verifies acceptance."""

import numpy as np
from scipy.optimize import OptimizeResult

from toytree.infer.src._sequence_coordinate_numba import (
    accumulate_message,
    optimize,
    prepare_edge,
)
from toytree.infer.src._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src._sequence_nni_backend import compiled_transitions


class CoordinateCache(EdgeLikelihoodCache):
    """Own mutable fixed-model directional buffers and their dependency validity.

    Edge data borrows these buffers and must be consumed before another update.
    Each directed edge owns separate storage; invalidation retains that storage
    for reuse until the entire cache is retired.
    """

    def __init__(self, *args, **kwargs):
        self._buffers = {}
        super().__init__(*args, **kwargs)
        self._sqrt_pi = np.sqrt(self.model._pi)
        self._rates = np.asarray(self.mixture.rates)
        self._weights = np.asarray(self.mixture.weights)
        self._q2 = self.model._q @ self.model._q

    def invalidate(self):
        """Release retained message buffers when retiring the cache."""
        super().invalidate()
        self._buffers.clear()

    def ensure(self, node, excluded):
        """Lazily rebuild missing directional dependencies without recursion."""
        stack = [(node, excluded, False)]
        while stack:
            u, v, ready = stack.pop()
            if (u, v) in self.messages:
                continue
            if ready:
                self._message(u, v)
                continue
            stack.append((u, v, True))
            for w in self.state.neighbors(u):
                if w != v and (w, u) not in self.messages:
                    stack.append((int(w), u, False))
        return self.messages[node, excluded]

    def transition(self, length):
        """Memoize checked category transitions within a bounded cache."""
        if length not in self.transitions:
            self.transitions[length] = compiled_transitions(
                self.model, np.array([length]), np.asarray(self.mixture.rates)
            )[0]
        return self.transitions[length]

    def change(self, u, v, length):
        """Bound transition memoization without scanning all edges per coordinate."""
        if self.state.length(u, v) == length:
            return
        self.state.set_length(u, v, length)
        self._version = self.state.version
        todo = [(u, int(w)) for w in self.state.neighbors(u) if w != v]
        todo += [(v, int(w)) for w in self.state.neighbors(v) if w != u]
        while todo:
            a, b = todo.pop()
            if (a, b) not in self.messages:
                continue
            del self.messages[a, b]
            todo.extend((b, int(w)) for w in self.state.neighbors(b) if w != a)
        if len(self.transitions) > 4 * len(self.state.nodes):
            self.transitions.clear()

    def _message(self, node, excluded):
        shape = (len(self.mixture.rates), len(self.counts), 4)
        key = (node, excluded)
        if key not in self._buffers:
            self._buffers[key] = np.empty(shape), np.empty(shape[:2])
        values, logs = self._buffers[key]
        if node in self.leaves:
            values[:] = self.leaves[node]
        else:
            values.fill(1.0)
        logs.fill(0.0)
        for neighbor, length in self.state.edges(node):
            if neighbor != excluded:
                partial, scale = self.messages[neighbor, node]
                accumulate_message(
                    values, logs, partial, scale, self.transition(length)
                )
        self.messages[node, excluded] = values, logs


def edge_data(cache, u, v):
    """Project fixed flanks into the reversible eigenbasis once per coordinate."""
    left, ls = cache.ensure(u, v)
    right, rs = cache.ensure(v, u)
    pi = cache.model._pi
    vectors = cache.model._eigenvectors
    coeff, scales = prepare_edge(left, right, ls, rs, cache._sqrt_pi, vectors)
    return (
        coeff,
        scales,
        left,
        right,
        cache._rates,
        cache._weights,
        cache.model._eigenvalues,
        vectors,
        pi,
        cache.model._q,
        cache._q2,
        cache.counts,
        cache.unknown,
        cache.nsites,
    )


def coordinate_candidate(tree, context, start, groups, upper, max_iter, tolerance):
    """Return an eligible candidate or None; never change the source tree.

    Groups with multiple stored edges, rooted trees, unary nodes and
    multifurcations use the existing general fitter. Failed coordinate sweeps
    return an unsuccessful result for the caller to record and fall back from.
    Numerical derivative and optimality verification remains in the public fit.
    """
    if (
        tree.is_rooted()
        or len(groups) != tree.nnodes - 1
        or any(len(indices) != 1 for _, indices in groups)
        or any(
            len(n.children) != (3 if n.is_root() else 2)
            for n in tree
            if not n.is_leaf()
        )
    ):
        return None
    cache = CoordinateCache(tree, None, backend="numpy", _context=context)
    lengths = np.array([n.dist for n in tree])
    for value, (_, indices) in zip(start, groups):
        child = indices[0]
        cache.change(child, tree[child].up.idx, float(value))
        lengths[child] = value
    order = [(n.idx, n.up.idx) for n in tree.traverse("preorder") if n.up]
    evaluations = 0
    success = False
    value = np.inf
    gradient = np.full(len(groups), np.nan)
    for sweep in range(min(int(max_iter), 40)):
        for u, v in order:
            data = edge_data(cache, u, v)
            length, count = optimize(lengths[u], upper, data)
            evaluations += count
            context.evaluations += count * len(context.rate_mixture.rates)
            cache.change(u, v, length)
            lengths[u] = length
        site, score = context.evaluate(lengths, True)
        evaluations += 1
        value = -float(site @ context.counts) / context.nsites
        if score is None or not np.isfinite(value):
            break
        gradient = np.array(
            [-score[indices[0]] / context.nsites for _, indices in groups]
        )
        values = np.array([lengths[indices[0]] for _, indices in groups])
        projected = gradient.copy()
        projected[(values <= 1e-8) & (gradient > 0)] = 0
        projected[(values >= upper - 1e-8) & (gradient < 0)] = 0
        if np.isfinite(projected).all() and np.max(np.abs(projected)) <= min(
            tolerance, 1e-6
        ):
            success = True
            break
    return OptimizeResult(
        x=np.array([lengths[indices[0]] for _, indices in groups]),
        fun=value,
        jac=gradient,
        success=success,
        nit=sweep + 1,
        nfev=evaluations,
        message=(
            "Coordinate projected score converged"
            if success
            else "Coordinate sweeps did not converge; using general fitter"
        ),
    )
