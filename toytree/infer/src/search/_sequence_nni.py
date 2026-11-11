"""Scaled directional messages and five-edge likelihoods for reversible NNI."""

from contextlib import contextmanager

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from toytree.infer.src.distance.sequence_likelihood import _INDICATORS
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_nni_backend import (
    compiled_transitions,
    resolve_backend,
    resolve_strategy,
    transitions,
)
from toytree.utils import ToytreeError


def _normalize(values):
    scale = values.max(axis=-1)
    return values / np.where(scale > 0, scale, 1)[..., None], scale


class EdgeLikelihoodCache:
    """Snapshot both directions of every edge, including category-specific scales.

    A message i->j conditions the i-side observations on the state at i and
    excludes the edge ij. Reversibility permits the stationary prior to be
    applied once wherever the two sides are combined. No traversal recursion.
    Private local commits retain unaffected messages. Rebuild after globally
    changing lengths, the model, or the rate mixture.
    """

    def __init__(
        self,
        tree,
        alignment,
        model=None,
        ambiguity="likelihood",
        rate_mixture=None,
        *,
        backend=None,
        _context=None,
    ):
        context = (
            _context
            if _context is not None
            else _SequencePruning(tree, alignment, model, ambiguity, rate_mixture)
        )
        self.tree = tree
        self.backend, self._kernel = resolve_backend(backend)
        self._accumulate = None
        if self._kernel is not None:
            from toytree.infer.src.likelihood._sequence_coordinate_numba import (
                accumulate_message,
            )

            self._accumulate = accumulate_message
        self.local_strategy = resolve_strategy(self.backend)
        self.state = NNIState(tree)
        self._version = self.state.version
        self._valid = True
        self.model = context.model
        self.mixture = context.rate_mixture
        self._model = self.model
        self._mixture = self.mixture
        self.counts, self.inverse, self.unknown = (
            context.counts,
            context.inverse,
            context.unknown,
        )
        self.nsites = context.nsites
        self.root = tree.treenode.idx
        indicators = np.vstack([_INDICATORS, np.ones(4)])
        self.leaves = {
            n.idx: indicators[context.patterns[:, n.idx]] for n in tree[: tree.ntips]
        }
        self.messages, self.transitions = {}, {}
        # Precompute each distinct edge length for every mixture category.
        for node in tree[:-1]:
            self.transition(node.dist)
        self._complete_messages()

    def _complete_messages(self):
        """Fill missing directions in dependency order, retaining valid arrays."""
        parent = {self.root: None}
        order = [self.root]
        for node in order:
            for neighbor in self.state.neighbors(node):
                if neighbor != parent[node]:
                    parent[neighbor] = node
                    order.append(neighbor)
        for node in reversed(order[1:]):
            if (node, parent[node]) not in self.messages:
                self._message(node, parent[node])
        for node in order:
            for neighbor in self.state.neighbors(node):
                if (
                    parent.get(neighbor) == node
                    and (node, neighbor) not in self.messages
                ):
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
        for neighbor, length in self.state.edges(node):
            if neighbor == excluded:
                continue
            partial, scale = self.messages[neighbor, node]
            if self._accumulate is not None:
                self._accumulate(values, logs, partial, scale, self.transition(length))
            else:
                contribution = partial @ self.transition(length).transpose(0, 2, 1)
                values, normalizer = _normalize(values * contribution)
                with np.errstate(divide="ignore"):
                    logs += scale + np.log(normalizer)
        self.messages[node, excluded] = values, logs

    def marginalize(self, category_logs):
        site = (
            category_logs[0].copy()
            if len(self.mixture.rates) == 1
            else logsumexp(
                category_logs + np.log(self.mixture.weights)[:, None], axis=0
            )
        )
        site[self.unknown] = 0.0
        return site

    def edge_loglikelihood(self, u, v):
        """Return compressed pattern scores by joining either side of any edge."""
        self._assert_current()
        left, ls = self.messages[u, v]
        right, rs = self.messages[v, u]
        probability = np.sum(
            left
            * (right @ self.transition(self.state.length(u, v)).transpose(0, 2, 1))
            * self.model._pi,
            axis=-1,
        )
        with np.errstate(divide="ignore"):
            logs = np.log(probability) + ls + rs
        return self.marginalize(logs)

    @property
    def graph(self):
        """Return a detached dictionary view for existing private diagnostics."""
        return {
            idx: dict(self.state.edges(idx)) for idx in range(len(self.state.nodes))
        }

    def _assert_current(self):
        if (
            not self._valid
            or self.state.version != self._version
            or self.model is not self._model
            or self.mixture is not self._mixture
        ):
            raise ToytreeError(
                "Stale NNI likelihood cache; rebuild after changing state."
            )

    def invalidate(self):
        """Retire directional messages after accepting a changed tree/model."""
        self._valid = False
        self.messages.clear()
        self.transitions.clear()

    def neighborhoods(self):
        """Yield lightweight alternatives without constructing any ToyTrees."""
        self._assert_current()
        for proposal in self.state.proposals():
            yield LocalNNI(
                self, proposal.u, proposal.v, proposal.clades, proposal.order
            )

    def materialize(self, local=None, lengths=None):
        """Build a tree for independent verification/refitting, then roll back."""
        self._assert_current()
        if local is None:
            return self.state.materialize()
        if local.cache is not self:
            raise ToytreeError("NNI proposal belongs to a different likelihood cache.")
        with self.state.trial(local.proposal, lengths):
            return self.state.materialize()

    def commit_local(self, local, lengths):
        """Commit one move while retaining unaffected directional messages."""
        with self.trial_moves([(local, lengths)], commit=True):
            pass

    @contextmanager
    def trial_moves(self, moves, *, commit=False, shared_flanks=False):
        """Score or commit compatible NNIs using their actual combined likelihood.

        This updates likelihood state, not a certified inference result. The
        caller remains responsible for acceptance and independent verification.
        Incoming component messages exclude the edited five edges and survive;
        messages pointing away from the edited centers must be recomputed.
        Any exception restores graph, messages, transitions, and version.
        """
        self._assert_current()
        moves = list(moves)
        if any(local.cache is not self for local, _ in moves):
            raise ToytreeError("NNI proposal belongs to a different likelihood cache.")
        old_messages = self.messages
        old_transitions = self.transitions
        version = self._version
        successful = False
        with self.state.trial_batch(
            [(local.proposal, lengths) for local, lengths in moves],
            commit=commit,
            shared_flanks=shared_flanks,
        ):
            try:
                self.messages = old_messages.copy()
                self.transitions = old_transitions.copy()
                centers = []
                # Inward components retain their old messages initially. If
                # another move lies inside a component, the dependency walk
                # below invalidates that message too (gains are not additive).
                for local, _ in moves:
                    pair = (local.u, local.v)
                    centers.extend(pair)
                    for idx, clade in enumerate(local.clades):
                        old_parent = pair[idx // 2]
                        new_parent = pair[local.order.index(idx) // 2]
                        incoming = self.messages.pop((clade, old_parent))
                        self.messages[clade, new_parent] = incoming
                # Remove obsolete keys, then invalidate dependencies outward.
                for key in list(self.messages):
                    if key[1] not in self.state.neighbors(key[0]):
                        del self.messages[key]
                pending = [
                    (center, int(other))
                    for center in centers
                    for other in self.state.neighbors(center)
                ]
                dirty = set(pending)
                for source, target in pending:
                    self.messages.pop((source, target), None)
                    for neighbor in self.state.neighbors(target):
                        key = (target, int(neighbor))
                        if neighbor != source and key not in dirty:
                            dirty.add(key)
                            pending.append(key)
                self._complete_messages()
                # Bound transition storage to current edge lengths.
                used = {
                    length
                    for node in range(len(self.state.nodes))
                    for _, length in self.state.edges(node)
                }
                self.transitions = {
                    length: matrix
                    for length, matrix in self.transitions.items()
                    if length in used
                }
                self._version = self.state.version
                yield self
                successful = True
            finally:
                if not commit or not successful:
                    self.messages = old_messages
                    self.transitions = old_transitions
                    self._version = version

    def materialize_batch(self, moves):
        """Build one independent tree for compatible proposals, then roll back."""
        self._assert_current()
        if any(local.cache is not self for local, _ in moves):
            raise ToytreeError("NNI batch belongs to a different likelihood cache.")
        with self.state.trial_batch(
            [(local.proposal, values) for local, values in moves]
        ):
            return self.state.materialize()


class LocalNNI:
    """Optimize four pendant component lengths and their central edge only."""

    def __init__(self, cache, u, v, clades, order):
        cache._assert_current()
        self.cache, self.u, self.v, self.clades, self.order = cache, u, v, clades, order
        self.proposal = cache.state.proposal(u, v, clades, order)
        self._compiled_sides = None
        self.sides = [cache.messages[i, p][0] for i, p in zip(clades, (u, u, v, v))]
        self.logs = sum(cache.messages[i, p][1] for i, p in zip(clades, (u, u, v, v)))
        self.start = np.array(
            [cache.state.length(i, p) for i, p in zip(clades, (u, u, v, v))]
            + [cache.state.length(u, v)]
        )
        self.evaluations = 0

    def _assert_current(self):
        """Reject candidates captured before a persistent-cache commit."""
        self.cache._assert_current()
        if self.proposal.version != self.cache.state.version:
            raise ToytreeError("Stale NNI proposal; obtain a new neighborhood.")

    def evaluate(self, lengths, gradient=True):
        """Return total log likelihood and optional five-edge analytical score."""
        self._assert_current()
        self.evaluations += 1
        cache = self.cache
        rates = np.asarray(cache.mixture.rates)
        cache._assert_current()
        if cache._kernel is not None:
            matrices = compiled_transitions(cache.model, lengths, rates)
            return self._evaluate_compiled(matrices, rates, gradient)
        matrices = transitions(cache.model, lengths, rates)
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
        if len(cache.mixture.rates) == 1:
            category_gradient[:, cache.unknown] = 0.0
            return score, np.einsum("si,s->i", category_gradient[0], cache.counts)
        responsibility = np.exp(
            category_logs + np.log(cache.mixture.weights)[:, None] - site[None, :]
        )
        responsibility[:, cache.unknown] = 0.0
        result = np.einsum(
            "ks,ksi,s->i", responsibility, category_gradient, cache.counts
        )
        return score, result

    def _evaluate_compiled(self, matrices, rates, gradient):
        """Fuse local four-state products; retain NumPy mixture marginalization."""
        cache = self.cache
        if self._compiled_sides is None:
            self._compiled_sides = tuple(self.sides)
        derivatives = rates[None, :, None, None] * (cache.model._q @ matrices)
        logs, scores = cache._kernel(
            self._compiled_sides,
            matrices,
            derivatives,
            cache.model._pi,
            np.asarray(self.order),
            self.logs,
            gradient,
        )
        site = cache.marginalize(logs)
        score = float(cache.counts @ site)
        if not gradient or not np.isfinite(score):
            return score, None
        if len(cache.mixture.rates) == 1:
            scores[:, cache.unknown] = 0.0
            return score, np.einsum("si,s->i", scores[0], cache.counts)
        responsibility = np.exp(
            logs + np.log(cache.mixture.weights)[:, None] - site[None, :]
        )
        responsibility[:, cache.unknown] = 0.0
        return score, np.einsum("ks,ksi,s->i", responsibility, scores, cache.counts)

    def fit(self, max_length, max_iter, tol):
        """Fit a candidate, optionally screening before checked fitting."""
        self._assert_current()
        self.screened = False
        if getattr(self.cache, "local_strategy", "checked") == "screen":
            from toytree.infer.src.search._sequence_quartet import screen_candidate

            result = screen_candidate(self, max_length)
            if result is not None:
                self.screened = True
                return result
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
        probe = objective
        if getattr(self.cache, "_kernel", None) is not None:
            from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

            probe = LocalProbeCache(self, fit.x, value).objective
        derivatives = [
            adaptive_derivative(probe, fit.x, i, bounds, check, value) for i in range(5)
        ]
        independent = np.array([item["estimate"] for item in derivatives])
        interior = (fit.x > 1e-5) & (fit.x < max_length - 1e-5)
        if probe is not objective and (
            not all(item["converged"] for item in derivatives)
            or not np.isfinite(independent).all()
            or np.max(np.abs(gradient[interior] - independent[interior]), initial=0)
            > check
        ):
            # Poorly conditioned factors may amplify roundoff. Recheck using
            # the original complete scorer, with exactly the same criteria.
            probe = objective
            derivatives = [
                adaptive_derivative(probe, fit.x, i, bounds, check, value)
                for i in range(5)
            ]
            independent = np.array([item["estimate"] for item in derivatives])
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
                if probe(trial, False) < value - 1e-9:
                    if probe is objective or objective(trial, False) < value - 1e-9:
                        raise ToytreeError("Local NNI optimality probe failed.")
        return fit.x, -value * self.cache.nsites
