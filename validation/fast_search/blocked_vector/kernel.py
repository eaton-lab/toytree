"""Prototype: bounded pattern blocks retain all category forward states."""
import numpy as np
from scipy.special import logsumexp
from toytree.infer.src.models.site_rates import _scaled_lengths
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

from validation.fast_search.simd_scaled.kernel import forward as vector_forward

original_evaluate = _SequencePruning.evaluate


class Blocks:
    def __init__(self, context, categories, budget=128 * 1024**2):
        n, m, _ = context._partials.shape
        degree = context._workspace.degree
        self.size = min(m, max(1, budget // (8 * (categories * (9*n+2) + 4*n + 4*degree + 4))))
        b = self.size
        self.partial = np.empty((categories, n, b, 4))
        self.contribution = np.empty_like(self.partial)
        self.logs = np.empty((categories, n, b))
        self.outside = np.empty((n, b, 4))
        self.prefix = np.empty((degree, b, 4))
        self.suffix = np.empty((b, 4))

    def evaluate(self, context, lengths, model_derivatives, rate_derivatives):
        # Charge logical category evaluations, as the unblocked evaluator does.
        # Physical block calls are recorded separately and do not inflate budgets.
        before = context.evaluations
        self.attempted_evaluations = 0
        self.forward_calls = self.reverse_calls = 0
        try:
            result = self._evaluate(context, lengths, model_derivatives, rate_derivatives)
            k = len(context.rate_mixture.rates)
            self.attempted_evaluations = k if result[1] is None else 2 * k
            return result
        finally:
            context.evaluations = before + self.attempted_evaluations

    def _evaluate(self, context, lengths, model_derivatives, rate_derivatives):
        workspace, model, mixture = context._workspace, context.model, context.rate_mixture
        k = len(mixture.rates)
        n, m, _ = context._partials.shape
        rates = np.asarray(mixture.rates)
        distances, transitions = [], []
        for cat, rate in enumerate(rates):
            self.attempted_evaluations = cat
            dist = _scaled_lengths(lengths, rate)
            self.attempted_evaluations = cat + 1
            transitions.append(context._transitions(dist))
            distances.append(dist)
        derivatives = [model._q @ matrix for matrix in transitions]
        edges = np.zeros((k, n))
        sensitivities = np.zeros((k, n-1, 4, 4)) if model_derivatives is not None else None
        roots = np.zeros((k, len(model_derivatives[1]))) if model_derivatives is not None else None
        sites = np.empty(m)
        invalid = False
        context.model_scores = None
        for begin in range(0, m, self.size):
            end = min(m, begin + self.size)
            width = end - begin
            unknown = context.unknown[begin:end]
            catlogs, rootprob = [], []
            for cat in range(k):
                partial = self.partial[cat, :, :width]
                partial[:context.ntips] = context._partials[:context.ntips, begin:end]
                self.attempted_evaluations = cat + 1
                probability, logs = vector_forward(
                    partial, self.logs[cat, :, :width],
                    self.contribution[cat, :, :width], transitions[cat],
                    workspace.offsets, workspace.children, context.ntips, model._pi,
                    unknown, True)
                rootprob.append(probability)
                catlogs.append(logs)
                self.forward_calls += 1
            joint = np.asarray(catlogs) + np.log(mixture.weights)[:, None]
            site = logsumexp(joint, axis=0)
            site[unknown] = 0
            sites[begin:end] = site
            if not np.isfinite(site).all():
                invalid = True
                continue
            posterior = np.exp(joint - site[None, :])
            for cat in range(k):
                counts = context.counts[begin:end] * posterior[cat]
                self.attempted_evaluations = k + cat + 1
                score, sensitivity = workspace.reverse(
                    self.partial[cat, :, :width], self.contribution[cat, :, :width],
                    transitions[cat], derivatives[cat], workspace.offsets,
                    workspace.children, model._pi, counts, unknown,
                    self.outside[:, :width], self.prefix[:, :width],
                    self.suffix[:width], model_derivatives is not None)
                self.reverse_calls += 1
                edges[cat] += score
                if model_derivatives is not None:
                    sensitivities[cat] += sensitivity
                    root_score = np.zeros((width, roots.shape[1]))
                    np.divide(self.partial[cat, -1, :width] @ model_derivatives[1].T,
                              rootprob[cat][:, None], out=root_score,
                              where=((counts > 0) & ~unknown)[:, None])
                    roots[cat] += counts @ root_score
        if invalid:
            return sites, None
        scores = np.zeros(n)
        context.alpha_score = 0.0
        if model_derivatives is not None:
            dq, dpi = model_derivatives
            context.model_scores = np.zeros(len(dpi))
        for cat, rate in enumerate(rates):
            scores += rate * edges[cat]
            if rate_derivatives is not None:
                context.alpha_score += rate_derivatives[cat] * (lengths[:-1] @ edges[cat, :-1])
            if model_derivatives is not None:
                gradient = roots[cat].copy()
                self.attempted_evaluations = k + cat + 1
                deriv = context._transition_derivatives(distances[cat], dq)
                for child in workspace.reverse_order:
                    gradient += np.einsum('ij,kij->k', sensitivities[cat, child], deriv[child])
                context.model_scores += gradient
        return sites, scores


def evaluate(self, lengths, gradient=False, model_derivatives=None, rate_derivatives=None):
    if not gradient or self._workspace is None or len(self.rate_mixture.rates) == 1:
        return original_evaluate(self, lengths, gradient, model_derivatives, rate_derivatives)
    k = len(self.rate_mixture.rates)
    if not hasattr(self, '_blocked_experiment') or self._blocked_experiment.partial.shape[0] != k:
        self._blocked_experiment = Blocks(self, k)
    return self._blocked_experiment.evaluate(self, lengths, model_derivatives, rate_derivatives)
