"""Scaled directional messages and five-edge likelihoods for reversible NNI."""

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

from toytree import Node, ToyTree
from toytree.utils import ToytreeError

from toytree.infer.src._sequence_verification import adaptive_derivative
from toytree.infer.src.sequence_likelihood import _INDICATORS
from toytree.infer.src.sequence_tree import _SequencePruning


def _normalize(values):
    scale = values.max(axis=-1)
    return values / np.where(scale > 0, scale, 1)[..., None], scale


class EdgeLikelihoodCache:
    """Snapshot both directions of every edge, including category-specific scales.

    A message i->j conditions the i-side observations on the state at i and
    excludes the edge ij. Reversibility permits the stationary prior to be
    applied once wherever the two sides are combined. No traversal recursion.
    Rebuild after accepting a move or globally changing lengths/model/mixture.
    """

    def __init__(
        self, tree, alignment, model=None, ambiguity="likelihood", rate_mixture=None
    ):
        context = _SequencePruning(tree, alignment, model, ambiguity, rate_mixture)
        self.tree = tree
        self.model = context.model
        self.mixture = context.rate_mixture
        self.counts, self.inverse, self.unknown = (
            context.counts,
            context.inverse,
            context.unknown,
        )
        self.nsites = context.nsites
        self.root = tree.treenode.idx
        self.graph = {n.idx: {} for n in tree}
        for node in tree[:-1]:
            self.graph[node.idx][node.up.idx] = node.dist
            self.graph[node.up.idx][node.idx] = node.dist
        indicators = np.vstack([_INDICATORS, np.ones(4)])
        self.leaves = {
            n.idx: indicators[context.patterns[:, n.idx]] for n in tree[: tree.ntips]
        }
        self.messages, self.transitions = {}, {}
        # Precompute each distinct edge length for every mixture category.
        for node in tree[:-1]:
            self.transition(node.dist)
        parent = {self.root: None}
        order = [self.root]
        for node in order:
            for neighbor in self.graph[node]:
                if neighbor != parent[node]:
                    parent[neighbor] = node
                    order.append(neighbor)
        for node in reversed(order[1:]):
            self._message(node, parent[node])
        for node in order:
            for neighbor in self.graph[node]:
                if parent.get(neighbor) == node:
                    self._message(node, neighbor)

    def transition(self, length):
        if length not in self.transitions:
            scaled = np.asarray(self.mixture.rates) * length
            if not np.isfinite(scaled).all():
                raise ToytreeError("Rate-scaled lengths exceed numerical precision.")
            self.transitions[length] = np.array(
                [self.model.transition_matrix(t) for t in scaled]
            )
        return self.transitions[length]

    def _message(self, node, excluded):
        shape = (len(self.mixture.rates), len(self.counts), 4)
        values = (
            np.ones(shape)
            if node not in self.leaves
            else np.broadcast_to(self.leaves[node], shape).copy()
        )
        logs = np.zeros(shape[:2])
        for neighbor, length in self.graph[node].items():
            if neighbor == excluded:
                continue
            partial, scale = self.messages[neighbor, node]
            contribution = partial @ self.transition(length).transpose(0, 2, 1)
            values, normalizer = _normalize(values * contribution)
            with np.errstate(divide="ignore"):
                logs += scale + np.log(normalizer)
        self.messages[node, excluded] = values, logs

    def marginalize(self, category_logs):
        site = logsumexp(category_logs + np.log(self.mixture.weights)[:, None], axis=0)
        site[self.unknown] = 0.0
        return site

    def edge_loglikelihood(self, u, v):
        """Return compressed pattern scores by joining either side of any edge."""
        left, ls = self.messages[u, v]
        right, rs = self.messages[v, u]
        probability = np.sum(
            left
            * (right @ self.transition(self.graph[u][v]).transpose(0, 2, 1))
            * self.model._pi,
            axis=-1,
        )
        with np.errstate(divide="ignore"):
            logs = np.log(probability) + ls + rs
        return self.marginalize(logs)

    def neighborhoods(self):
        """Yield both interchanges around each degree-three internal edge."""
        for u in sorted(self.graph):
            if len(self.graph[u]) != 3:
                continue
            for v in sorted(self.graph[u]):
                if v <= u or len(self.graph[v]) != 3:
                    continue
                a, b = sorted(i for i in self.graph[u] if i != v)
                c, d = sorted(i for i in self.graph[v] if i != u)
                for order in ((0, 2, 1, 3), (0, 3, 2, 1)):
                    yield LocalNNI(self, u, v, (a, b, c, d), order)

    def materialize(self, local=None, lengths=None):
        """Make a new unrooted tree; tip features survive, internal metadata do not."""
        graph = {i: dict(neighbors) for i, neighbors in self.graph.items()}
        if local is not None:
            u, v = local.u, local.v
            for endpoint, parent in zip(local.clades, (u, u, v, v)):
                del graph[parent][endpoint]
                del graph[endpoint][parent]
            for position, clade in enumerate(local.order):
                endpoint = local.clades[clade]
                parent = u if position < 2 else v
                graph[parent][endpoint] = graph[endpoint][parent] = float(
                    lengths[clade]
                )
            graph[u][v] = graph[v][u] = float(lengths[4])
        copied = self.tree.copy()
        nodes = dict(enumerate(copied))
        for node in nodes.values():
            node._up, node._children = None, ()
        for idx in graph:
            if len(graph[idx]) != 1:
                nodes[idx] = Node()
        pending = [(self.root, None)]
        while pending:
            node, parent = pending.pop()
            for child, length in sorted(graph[node].items()):
                if child != parent:
                    nodes[node]._add_child(nodes[child])
                    nodes[child]._dist = length
                    pending.append((child, node))
        nodes[self.root]._dist = 0.0
        return ToyTree(nodes[self.root])


class LocalNNI:
    """Optimize four pendant component lengths and their central edge only."""

    def __init__(self, cache, u, v, clades, order):
        self.cache, self.u, self.v, self.clades, self.order = cache, u, v, clades, order
        self.sides = [cache.messages[i, p][0] for i, p in zip(clades, (u, u, v, v))]
        self.logs = sum(cache.messages[i, p][1] for i, p in zip(clades, (u, u, v, v)))
        self.start = np.array(
            [cache.graph[i][p] for i, p in zip(clades, (u, u, v, v))]
            + [cache.graph[u][v]]
        )
        self.evaluations = 0

    def evaluate(self, lengths, gradient=True):
        """Return total log likelihood and optional five-edge analytical score."""
        self.evaluations += 1
        cache = self.cache
        rates = np.asarray(cache.mixture.rates)
        matrices = []
        # Trial transitions are not cached across optimizer steps: bound memory.
        for length in lengths:
            scaled = rates * length
            if not np.isfinite(scaled).all():
                raise ToytreeError("Rate-scaled lengths exceed numerical precision.")
            matrices.append(
                np.array([cache.model.transition_matrix(t) for t in scaled])
            )
        contributions = [
            side @ p.transpose(0, 2, 1) for side, p in zip(self.sides, matrices)
        ]
        a, b, c, d = self.order
        left, ls = _normalize(contributions[a] * contributions[b])
        right, rs = _normalize(contributions[c] * contributions[d])
        propagated = right @ matrices[4].transpose(0, 2, 1)
        probability = np.sum(left * propagated * cache.model._pi, axis=-1)
        with np.errstate(divide="ignore"):
            category_logs = self.logs + np.log(ls) + np.log(rs) + np.log(probability)
        site = cache.marginalize(category_logs)
        score = float(cache.counts @ site)
        if not gradient or not np.isfinite(score):
            return score, None
        category_gradient = np.zeros((*probability.shape, 5))
        safe_ls = np.where(ls > 0, ls, 1)[..., None]
        safe_rs = np.where(rs > 0, rs, 1)[..., None]
        for i, other in ((a, b), (b, a), (c, d), (d, c)):
            derivative = self.sides[i] @ (
                rates[:, None, None] * (cache.model._q @ matrices[i])
            ).transpose(0, 2, 1)
            product = derivative * contributions[other]
            if i in (a, b):
                numerator = np.sum(
                    product / safe_ls * propagated * cache.model._pi, axis=-1
                )
            else:
                numerator = np.sum(
                    left
                    * ((product / safe_rs) @ matrices[4].transpose(0, 2, 1))
                    * cache.model._pi,
                    axis=-1,
                )
            np.divide(
                numerator,
                probability,
                out=category_gradient[:, :, i],
                where=probability > 0,
            )
        derivative = right @ (
            rates[:, None, None] * (cache.model._q @ matrices[4])
        ).transpose(0, 2, 1)
        np.divide(
            np.sum(left * derivative * cache.model._pi, axis=-1),
            probability,
            out=category_gradient[:, :, 4],
            where=probability > 0,
        )
        responsibility = np.exp(
            category_logs + np.log(cache.mixture.weights)[:, None] - site[None, :]
        )
        responsibility[:, cache.unknown] = 0.0
        result = np.einsum(
            "ks,ksi,s->i", responsibility, category_gradient, cache.counts
        )
        return score, result

    def fit(self, max_length, max_iter, tol):
        """Check local bounded optimization against independent numerical scores."""
        bounds = [(0.0, max_length)] * 5

        def objective(values, jac=True):
            score, gradient = self.evaluate(values, jac)
            value = -score / self.cache.nsites
            return (
                (
                    value,
                    np.zeros(5) if gradient is None else -gradient / self.cache.nsites,
                )
                if jac
                else value
            )

        start = self.start.copy()
        if not np.isfinite(objective(start, False)):
            start = np.maximum(start, min(0.01, max_length))
        initial = objective(start, False)
        if not np.isfinite(initial):
            raise ToytreeError("No finite local NNI starting likelihood.")
        fit = minimize(
            objective,
            start,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options=dict(maxiter=max_iter, ftol=1e-14, gtol=tol * 0.1, maxls=50),
        )
        check = max(1e-5, 10 * tol)

        def projected(values, gradient):
            grad = gradient.copy()
            grad[(values <= 1e-8) & (grad > 0)] = 0
            grad[(values >= max_length - 1e-8) & (grad < 0)] = 0
            return float(np.max(np.abs(grad)))

        if not fit.success or projected(fit.x, fit.jac) > check:
            fit = minimize(
                objective,
                fit.x,
                jac=True,
                method="SLSQP",
                bounds=bounds,
                options=dict(maxiter=max_iter, ftol=1e-14),
            )
        if not fit.success or not np.isfinite(fit.fun):
            raise ToytreeError("Local NNI optimization failed: " + str(fit.message))
        value, gradient = objective(fit.x)
        # Short branches can make a fixed finite-difference step inaccurate.
        # Refine using objective values alone, never analytic-score agreement.
        derivatives = [
            adaptive_derivative(objective, fit.x, i, bounds, check, value)
            for i in range(5)
        ]
        independent = np.array([item["estimate"] for item in derivatives])
        interior = (fit.x > 1e-5) & (fit.x < max_length - 1e-5)
        if (
            not all(item["converged"] for item in derivatives)
            or not np.isfinite(gradient).all()
            or not np.isfinite(independent).all()
            or np.max(np.abs(gradient[interior] - independent[interior]), initial=0)
            > check
            or projected(fit.x, gradient) > check
            or value > initial + 1e-9
        ):
            raise ToytreeError(
                "Local NNI derivative or optimality verification failed."
            )
        # A separate feasible neighborhood probe includes boundary coordinates.
        for i, x in enumerate(fit.x):
            h = max(1e-6, abs(x) * 1e-4)
            for sign in (-1, 1):
                trial = fit.x.copy()
                trial[i] = np.clip(x + sign * h, 0, max_length)
                if objective(trial, False) < value - 1e-9:
                    raise ToytreeError("Local NNI optimality probe failed.")
        return fit.x, -value * self.cache.nsites
