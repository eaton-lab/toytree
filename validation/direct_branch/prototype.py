"""Direct coordinate-sweep experiment with independent full-tree convergence."""

import numpy as np

from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.direct_branch.kernel import accumulate_message, optimize
from validation.incremental_branch.prototype import IncrementalEdges


class CompiledEdges(IncrementalEdges):
    """Experimental compiled directional products with the same lazy invalidation."""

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
        values = (
            np.ones(shape)
            if node not in self.leaves
            else np.broadcast_to(self.leaves[node], shape).copy()
        )
        logs = np.zeros(shape[:2])
        for neighbor, length in self.state.edges(node):
            if neighbor != excluded:
                partial, scale = self.messages[neighbor, node]
                accumulate_message(
                    values, logs, partial, scale, self.transition(length)
                )
        self.messages[node, excluded] = values, logs
        self.recomputed += 1


def edge_data(cache, u, v):
    """Project fixed flanks into the reversible eigenbasis once per coordinate."""
    left, ls = cache.ensure(u, v)
    right, rs = cache.ensure(v, u)
    pi = cache.model._pi
    vectors = cache.model._eigenvectors
    coeff = ((left * np.sqrt(pi)) @ vectors) * ((right * np.sqrt(pi)) @ vectors)
    return (
        coeff,
        ls + rs,
        left,
        right,
        np.asarray(cache.mixture.rates),
        np.asarray(cache.mixture.weights),
        cache.model._eigenvalues,
        vectors,
        pi,
        cache.model._q,
        cache.model._q @ cache.model._q,
        cache.counts,
        cache.unknown,
        cache.nsites,
    )


def fit(tree, alignment, model, mixture=None, max_sweeps=40):
    """Fit individual edges on an unrooted binary tree; report failures explicitly."""
    if tree.is_rooted() or any(
        len(n.children) != (3 if n.is_root() else 2) for n in tree if not n.is_leaf()
    ):
        raise ValueError("Prototype requires an unrooted binary tree.")
    cache = CompiledEdges(tree, alignment, model, rate_mixture=mixture)
    context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
    lengths = np.array([n.dist for n in tree])
    initial = -float(context.evaluate(lengths)[0] @ context.counts) / context.nsites
    order = [(n.idx, n.up.idx) for n in tree.traverse("preorder") if n.up]
    evaluations = 0
    converged = False
    for sweep in range(max_sweeps):
        for u, v in order:
            data = edge_data(cache, u, v)
            length, count = optimize(lengths[u], 10.0, data)
            evaluations += count
            cache.change(u, v, length)
            lengths[u] = length
        site, score = context.evaluate(lengths, True)
        projected = -score[:-1] / context.nsites
        projected[(lengths[:-1] <= 1e-8) & (projected > 0)] = 0
        projected[(lengths[:-1] >= 10 - 1e-8) & (projected < 0)] = 0
        violation = float(np.max(np.abs(projected)))
        if np.isfinite(violation) and violation <= 1e-5:
            converged = True
            break
    value = -float(site @ context.counts) / context.nsites
    groups = [(None, [i]) for i in range(tree.nnodes - 1)]
    probes = FixedEdgeLikelihood(context, lengths, groups)
    verified = np.isfinite(value) and value <= initial + 1e-9
    improvement = 0.0
    flat = []
    for i, x in enumerate(lengths[:-1]):
        h = max(1e-6, abs(x) * 1e-4)
        lo, hi = max(0.0, x - h), min(10.0, x + h)
        fa, fb = probes.objective(i, lo), probes.objective(i, hi)
        fd = (fb - fa) / (hi - lo)
        if 1e-5 < x < 10 - 1e-5:
            verified &= abs(fd + score[i] / context.nsites) <= 1e-5
        improvement = max(improvement, value - min(fa, fb))
        hflat = min(2.5, max(0.01, abs(x) * 0.1))
        flat.append(
            abs(probes.objective(i, max(0.0, x - hflat)) - value) < 1e-12
            and abs(probes.objective(i, min(10.0, x + hflat)) - value) < 1e-12
        )
    verified &= violation <= 1e-5 and improvement <= 1e-9 and not all(flat)
    result = tree.copy()
    for node in result:
        node._dist = lengths[node.idx]
    result._update()
    return result, dict(
        converged=converged,
        verified=bool(verified),
        sweeps=sweep + 1,
        evaluations=evaluations,
        violation=violation,
        score=float(site @ context.counts),
        messages=cache.recomputed,
    )
