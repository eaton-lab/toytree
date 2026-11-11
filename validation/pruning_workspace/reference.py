"""Frozen pre-workspace pruning reference; validation only."""
import numpy as np
from scipy.special import logsumexp
from toytree.utils import ToytreeError
from toytree.infer.src.sequence_tree import (
    _validate_mixture, _validate_tree_model, _alignment, _INDICATORS,
    _scaled_lengths, _FORWARD_CACHE_BYTES, _normalized, _sum_states,
)

class _SequencePruning:
    """Compiled tree/alignment context with compressed original-order patterns."""

    def __init__(self, tree, alignment, model, ambiguity, rate_mixture=None):
        self.rate_mixture = _validate_mixture(rate_mixture)
        self.model = _validate_tree_model(tree, model)
        if ambiguity not in ("likelihood", "missing"):
            raise ToytreeError("ambiguity must be 'likelihood' or 'missing'.")
        codes, labels = _alignment(
            alignment,
            "fractional" if ambiguity == "likelihood" else "missing",
            minimum=1,
        )
        if set(labels) != set(tree.get_tip_labels()):
            raise ToytreeError("Alignment labels must exactly match tree tips.")
        order = [labels.index(n.name) for n in tree[: tree.ntips]]
        codes = codes[order]
        self.n_observed = (codes >= 0).sum(axis=0)
        self.patterns, self.inverse, self.counts = np.unique(
            codes.T, axis=0, return_inverse=True, return_counts=True
        )
        self.nodes = list(tree)
        self.children = [tuple(c.idx for c in n.children) for n in tree]
        self.ntips, self.nsites = tree.ntips, codes.shape[1]
        self.tip_observed = (codes >= 0).sum(axis=1)
        indicators = np.vstack([_INDICATORS, np.ones(4)])
        self.unknown = (self.patterns < 0).all(axis=1)
        self._partials = np.empty((len(self.nodes), len(self.counts), 4))
        # Leaf indicators are constant: store them once in the working buffer.
        for idx in range(tree.ntips):
            self._partials[idx] = indicators[self.patterns[:, idx]]
        self._logscale = np.zeros((len(self.nodes), len(self.counts)))
        self._contributions = None
        self.evaluations = 0

    def _transitions(self, lengths):
        """Batch spectral transitions, retaining the public precision checks."""
        model = self.model
        distances, inverse = np.unique(lengths[:-1], return_inverse=True)
        with np.errstate(over="ignore"):
            decay = np.exp(distances[:, None] * model._eigenvalues)
        vectors = model._eigenvectors
        matrices = (vectors[None, :, :] * decay[:, None, :]) @ vectors.T
        matrices *= np.sqrt(model._pi[None, :] / model._pi[:, None])
        matrices[distances == 0] = np.eye(4)
        if (
            not np.isfinite(matrices).all()
            or matrices.min(initial=0) < -1e-10
            or not np.allclose(matrices.sum(axis=2), 1, atol=1e-10)
        ):
            raise ToytreeError("Transition probabilities lost numerical precision.")
        np.maximum(matrices, 0, out=matrices)
        matrices /= matrices.sum(axis=2)[:, :, None]
        return matrices[inverse]

    def _transition_derivatives(self, lengths, dq):
        """Spectral Frechet derivatives, stable at repeated eigenvalues.

        Divided differences use the larger exponent and expm1; no eigenvector
        derivatives or division by a vanishing eigenvalue gap are required.
        """
        model = self.model
        values, vectors = model._eigenvalues, model._eigenvectors
        rootpi = np.sqrt(model._pi)
        transformed = (
            vectors.T @ (rootpi[None, :, None] * dq / rootpi[None, None, :]) @ vectors
        )
        # The stationary eigenvalue is identically zero for every valid Q.
        # Enforce its exact derivative rather than amplifying roundoff at long t.
        transformed[:, -1, -1] = 0
        distances, inverse = np.unique(lengths[:-1], return_inverse=True)
        gap = np.abs(values[:, None] - values[None, :])
        high = np.maximum(values[:, None], values[None, :])
        with np.errstate(over="ignore", invalid="ignore"):
            z = distances[:, None, None] * gap
            divided = np.broadcast_to(distances[:, None, None], z.shape).copy()
            np.divide(-np.expm1(-z), gap, out=divided, where=gap != 0)
            divided *= np.exp(distances[:, None, None] * high)
        # No model effect on an exactly zero-length transition.
        divided[distances == 0] = 0
        result = vectors @ (divided[:, None] * transformed[None]) @ vectors.T
        result *= rootpi[None, :] / rootpi[:, None]
        return result[inverse]

    def evaluate(
        self, lengths, gradient=False, model_derivatives=None, rate_derivatives=None
    ):
        """Marginalize a single site category over the entire tree."""
        mixture = self.rate_mixture
        if mixture.rates == (1.0,):
            return self._evaluate_category(lengths, gradient, model_derivatives)
        # Posterior category weights need all likelihoods before scoring. Keep
        # forward states only when their total storage fits the private cap;
        # larger alignments retain the original two-pass calculation.
        category_bytes = (
            2 * self._partials.nbytes
            + (len(lengths) - 1) * 16 * 8
            + 2 * len(self.counts) * 8
        )
        cache = (
            []
            if gradient and category_bytes * len(mixture.rates) <= _FORWARD_CACHE_BYTES
            else None
        )
        logs = np.array(
            [
                self._evaluate_category(_scaled_lengths(lengths, rate), capture=cache)[
                    0
                ]
                for rate in mixture.rates
            ]
        )
        joint = logs + np.log(mixture.weights)[:, None]
        site = logsumexp(joint, axis=0)
        site[self.unknown] = 0
        self.model_scores = None
        if not gradient or not np.isfinite(site).all():
            return site, None
        posterior = np.exp(joint - site[None, :])
        scores = np.zeros(len(lengths))
        model_scores = (
            None if model_derivatives is None else np.zeros(len(model_derivatives[0]))
        )
        self.alpha_score = 0.0
        for category, (rate, responsibility) in enumerate(
            zip(mixture.rates, posterior)
        ):
            _, edge_score = self._evaluate_category(
                _scaled_lengths(lengths, rate),
                True,
                model_derivatives,
                pattern_weights=self.counts * responsibility,
                forward=None if cache is None else cache[category],
            )
            if cache is not None:
                cache[category] = None
            scores += rate * edge_score
            if rate_derivatives is not None:
                self.alpha_score += rate_derivatives[category] * (
                    lengths[:-1] @ edge_score[:-1]
                )
            if model_scores is not None:
                model_scores += self.model_scores
        self.model_scores = model_scores
        return site, scores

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
            contributions = (
                self._contributions if gradient or capture is not None else None
            )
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
                denominator = _sum_states(context * contributions[child])
                derivative = partials[child] @ (self.model._q @ transitions[child]).T
                score = np.zeros(m)
                np.divide(
                    _sum_states(context * derivative),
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
