"""Fixed-model likelihood probes with unchanged subtrees cached once."""

import numpy as np
from scipy.special import logsumexp

from toytree.infer.src.models.site_rates import _scaled_lengths


def _product(left, right):
    """Multiply scaled partials without dividing by possibly zero entries."""
    values = left[0] * right[0]
    scale = values.max(axis=1)
    with np.errstate(divide="ignore"):
        logs = left[1] + right[1] + np.log(scale)
    return values / np.where(scale > 0, scale, 1)[:, None], logs


class FixedEdgeLikelihood:
    """Evaluate one observable edge-group sum with all other sums fixed.

    Prefix/suffix products retain zero probabilities and support multifurcations
    in linear traversal work. Groups containing multiple stored edges retain
    full pruning: multiplying transitions at the original allocated lengths
    avoids changing floating-point behavior near zero. The cache is valid only
    for its fixed model, mixture, and baseline lengths.
    """

    def __init__(self, context, lengths, groups, allocations=None):
        self.context = context
        self.model = context.model
        self.mixture = context.rate_mixture
        self.representatives = [indices[0] for _, indices in groups]
        self.lengths = lengths.copy()
        self.groups = groups
        self.allocations = allocations
        self.categories = []
        m = len(context.counts)
        identity = (np.ones((m, 4)), np.zeros(m))
        wanted = {indices[0] for _, indices in groups if len(indices) == 1}
        if not wanted:
            return
        for rate in self.mixture.rates:
            scaled = _scaled_lengths(lengths, rate)
            context._evaluate_category(scaled)
            transitions = context._transitions(scaled)
            partials, logs = context._partials, context._logscale
            if context._workspace is not None:
                from toytree.infer.src.likelihood._sequence_edge_cache_numba import (
                    factors,
                )

                workspace = context._workspace
                left, flank_logs = factors(
                    partials,
                    logs,
                    transitions,
                    workspace.offsets,
                    workspace.children,
                    self.model._pi,
                )
                self.categories.append(
                    {
                        child: (left[child], partials[child].copy(), flank_logs[child])
                        for child in wanted
                    }
                )
                continue
            outside = {
                len(context.nodes) - 1: (
                    np.broadcast_to(self.model._pi, (m, 4)),
                    np.zeros(m),
                )
            }
            edges = {}
            for parent in range(len(context.nodes) - 1, -1, -1):
                children = context.children[parent]
                if not children:
                    continue
                contributions = [
                    (partials[c] @ transitions[c].T, logs[c]) for c in children
                ]
                prefix = [outside.pop(parent)]
                for contribution in contributions[:-1]:
                    prefix.append(_product(prefix[-1], contribution))
                suffix = identity
                for pos in range(len(children) - 1, -1, -1):
                    child = children[pos]
                    flank, flanklog = _product(prefix[pos], suffix)
                    if child in wanted:
                        edges[child] = (
                            flank,
                            partials[child].copy(),
                            flanklog + logs[child],
                        )
                    if context.children[child]:
                        outside[child] = (flank @ transitions[child], flanklog)
                    if pos:
                        suffix = _product(suffix, contributions[pos])
            self.categories.append(edges)

    def evaluate(self, group, length):
        """Return compressed pattern log likelihoods for a trial group length."""
        indices = self.groups[group][1]
        if len(indices) > 1:
            lengths = self.lengths.copy()
            total = lengths[indices].sum()
            shares = (
                lengths[indices] / total
                if total
                else np.full(len(indices), 1 / len(indices))
            )
            if self.allocations is not None:
                shares = self.allocations[group]
            lengths[indices] = length * shares
            return self.context.evaluate(lengths)[0]
        child = self.representatives[group]
        logs = []
        for rate, edges in zip(self.mixture.rates, self.categories):
            left, right, scale = edges[child]
            transition = self.context._transitions(np.array([length * rate, 0.0]))[0]
            probability = np.sum(left * (right @ transition.T), axis=1)
            with np.errstate(divide="ignore"):
                logs.append(scale + np.log(probability))
            self.context.evaluations += 1
        if len(logs) == 1:
            site = logs[0]
        else:
            site = logsumexp(
                np.array(logs) + np.log(self.mixture.weights)[:, None], axis=0
            )
        site[self.context.unknown] = 0
        return site

    def objective(self, group, length):
        """Verify an edge using positive states and one bounded preparation cache."""
        if self.context._workspace is not None and len(self.groups[group][1]) == 1:
            from toytree.infer.src.likelihood._sequence_edge_numba import (
                objective as single_objective,
            )
            from toytree.infer.src.likelihood._sequence_edge_numba import (
                prepare_mixture_scales as prepare,
            )
            from toytree.infer.src.likelihood._sequence_edge_numba import (
                prepared_objective as objective,
            )

            if getattr(self, "_active_probe_group", None) != group:
                edges = [cat[self.representatives[group]] for cat in self.categories]
                factors = tuple(tuple(edge[i] for edge in edges) for i in range(3))
                model = self.model
                arguments = (
                    *factors,
                    np.asarray(self.mixture.rates),
                    np.asarray(self.mixture.weights),
                    model._eigenvalues,
                    model._eigenvectors,
                    model._pi,
                    self.context.counts,
                    self.context.unknown,
                    self.context.nsites,
                )
                self._active_probe_arguments = arguments
                self._active_probe_scales = (
                    prepare(factors[2], arguments[4])
                    if len(self.mixture.rates) > 1
                    else None
                )
                self._active_probe_group = group
            args = self._active_probe_arguments
            value = (
                objective(length, *args, *self._active_probe_scales)
                if self._active_probe_scales is not None
                else single_objective(length, *args)
            )
            if not np.isnan(value):
                self.context.evaluations += len(self.mixture.rates)
                return value
        return (
            -float(self.context.counts @ self.evaluate(group, length))
            / self.context.nsites
        )
