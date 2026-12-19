"""Frozen category kernel before release profiling; globals supplied by harness."""

import numpy as np


def _evaluate_category(
    self,
    lengths,
    gradient=False,
    model_derivatives=None,
    pattern_weights=None,
    forward=None,
    capture=None,
):
    """Return pattern log-likelihoods and optional incoming-edge scores."""
    n = len(self.nodes)
    m = len(self.counts)
    self.evaluations += 1
    if forward is None:
        partials = self._partials
        logscale = self._logscale
        logscale.fill(0)
        transitions = self._transitions(lengths)
        if (gradient or capture is not None) and self._contributions is None:
            self._contributions = np.empty_like(partials)
        contributions = self._contributions if gradient or capture is not None else None
        for idx, children in enumerate(self.children):
            if not children:
                continue
            current = np.ones((m, 4))
            for child in children:
                p = transitions[child]
                contribution = partials[child] @ p.T
                if contributions is not None:
                    contributions[child] = contribution
                current, scale = _normalized(current * contribution)
                with np.errstate(divide="ignore"):
                    logscale[idx] += logscale[child] + np.log(scale)
            partials[idx] = current
        rootprob = partials[-1] @ self.model._pi
        with np.errstate(divide="ignore"):
            site = logscale[-1] + np.log(rootprob)
        # Fully unknown columns integrate to exactly one.
        unknown = self.unknown
        site[unknown] = 0.0
        if capture is not None:
            capture.append(
                (partials.copy(), contributions.copy(), transitions, rootprob, site)
            )
    else:
        partials, contributions, transitions, rootprob, site = forward
    unknown = self.unknown
    if not gradient or (pattern_weights is None and not np.isfinite(site).all()):
        return site, None
    counts = self.counts if pattern_weights is None else pattern_weights
    active = (counts > 0) & ~unknown
    outside = [None] * n
    outside[-1] = np.broadcast_to(self.model._pi, (m, 4))
    scores = np.zeros(n)
    self.model_scores = None
    if model_derivatives is not None:
        dq, dpi = model_derivatives
        transition_derivatives = self._transition_derivatives(lengths, dq)
        root_score = np.zeros((m, len(dpi)))
        np.divide(
            partials[-1] @ dpi.T,
            rootprob[:, None],
            out=root_score,
            where=active[:, None],
        )
        self.model_scores = counts @ root_score
    for parent in range(n - 1, -1, -1):
        children = self.children[parent]
        if not children:
            continue
        prefix = [np.ones((m, 4))]
        for child in children[:-1]:
            prefix.append(_normalized(prefix[-1] * contributions[child])[0])
        suffix = np.ones((m, 4))
        for position in range(len(children) - 1, -1, -1):
            child = children[position]
            context = _normalized(outside[parent] * prefix[position] * suffix)[0]
            denominator = np.sum(context * contributions[child], axis=1)
            derivative = partials[child] @ (self.model._q @ transitions[child]).T
            score = np.zeros(m)
            np.divide(
                np.sum(context * derivative, axis=1),
                denominator,
                out=score,
                where=active,
            )
            scores[child] = counts @ score
            if model_derivatives is not None:
                weights = np.zeros(m)
                np.divide(counts, denominator, out=weights, where=active)
                sensitivity = context.T @ (partials[child] * weights[:, None])
                self.model_scores += np.einsum(
                    "ij,kij->k", sensitivity, transition_derivatives[child]
                )
            if self.children[child]:
                outside[child] = _normalized(context @ transitions[child])[0]
            if position:
                suffix = _normalized(suffix * contributions[child])[0]
        outside[parent] = None
    return site, scores


def _normalized(values):
    """Rescale four DNA states, retaining zeros and nonfinite propagation.

    Column-wise ufuncs avoid the strided four-element reduction per pattern.
    They select the same maximum without changing normalization arithmetic.
    """
    scale = np.maximum(
        np.maximum(values[:, 0], values[:, 1]),
        np.maximum(values[:, 2], values[:, 3]),
    )
    safe = np.where(scale > 0, scale, 1.0)
    return values / safe[:, None], scale
