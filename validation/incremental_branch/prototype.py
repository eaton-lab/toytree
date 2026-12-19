"""Experimental coordinate warm starts; never used by public inference."""

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions


class IncrementalEdges(EdgeLikelihoodCache):
    """Invalidate only messages whose component contains a changed edge."""

    def __init__(self, *args, **kwargs):
        self.recomputed = 0
        super().__init__(*args, **kwargs)

    def _message(self, node, excluded):
        super()._message(node, excluded)
        self.recomputed += 1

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

    def change(self, u, v, length):
        """Invalidate both outward dependency cones, retaining edge flank data."""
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
        # Trials are never cached. Retain transitions only for current lengths.
        current = {
            length
            for n in range(len(self.state.nodes))
            for _, length in self.state.edges(n)
        }
        self.transitions = {
            k: value for k, value in self.transitions.items() if k in current
        }

    def objective(self, u, v):
        """Capture valid flanks for repeated single-edge trial evaluations."""
        left, ls = self.ensure(u, v)
        right, rs = self.ensure(v, u)
        rates = np.asarray(self.mixture.rates)
        logweights = np.log(self.mixture.weights)[:, None]

        def evaluate(values):
            matrix = compiled_transitions(self.model, np.asarray(values), rates)[0]
            derivative = rates[:, None, None] * (self.model._q @ matrix)
            probability = np.sum(
                left * (right @ matrix.transpose(0, 2, 1)) * self.model._pi, axis=-1
            )
            numerator = np.sum(
                left * (right @ derivative.transpose(0, 2, 1)) * self.model._pi, axis=-1
            )
            with np.errstate(divide="ignore", invalid="ignore"):
                logs = np.log(probability) + ls + rs + logweights
                site = logsumexp(logs, axis=0)
                responsibility = np.exp(logs - site)
                scores = np.where(probability > 0, numerator / probability, 0)
            site[self.unknown] = 0
            responsibility[:, self.unknown] = 0
            score = np.sum(responsibility * scores, axis=0)
            return (
                -float(site @ self.counts) / self.nsites,
                np.array([-float(score @ self.counts) / self.nsites]),
            )

        return evaluate


def warm_start(tree, alignment, model, mixture=None, sweeps=1):
    """Try finite improving coordinates, then return a separate starting tree."""
    cache = IncrementalEdges(
        tree, alignment, model, rate_mixture=mixture, backend="numba"
    )
    order = [(n.idx, n.up.idx) for n in tree.traverse("preorder") if n.up]
    evaluations = 0
    for _ in range(sweeps):
        for u, v in order:
            objective = cache.objective(u, v)
            start = cache.state.length(u, v)
            before = objective([start])[0]
            fit = minimize(
                objective,
                [start],
                jac=True,
                method="L-BFGS-B",
                bounds=[(0.0, 10.0)],
                options=dict(maxiter=50, ftol=1e-14, gtol=1e-7, maxls=50),
            )
            evaluations += fit.nfev
            if np.isfinite(fit.fun) and fit.fun <= before:
                cache.change(u, v, float(fit.x[0]))
    result = tree.copy()
    for node in result[:-1]:
        node._dist = cache.state.length(node.idx, node.up.idx)
    result._update()
    return result, dict(evaluations=evaluations, messages=cache.recomputed)
