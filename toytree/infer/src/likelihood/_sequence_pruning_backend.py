"""Explicit optional pruning backend and reusable workspace ownership."""


import numpy as np

from toytree.infer.src._shared._sequence_search_config import setting
from toytree.utils import ToytreeError


def workspace(context):
    """Resolve the backend once; NumPy never imports the optional compiler."""
    backend = setting("pruning_backend")
    if backend == "numpy":
        return None
    if backend != "numba":
        raise ToytreeError("TOYTREE_PRUNING_BACKEND must be 'numpy' or 'numba'.")
    try:
        from toytree.infer.src.likelihood._sequence_pruning_bounded_numba import reverse
        from toytree.infer.src.likelihood._sequence_pruning_simd_numba import forward
    except ImportError as exc:
        raise ToytreeError(
            "The numba pruning backend requires the optional "
            "toytree[acceleration] extra."
        ) from exc
    return PruningWorkspace(context, forward, reverse)


class PruningWorkspace:
    """Store topology and scratch arrays for one context, never across fits."""

    def __init__(self, context, forward, reverse):
        self.forward, self.reverse = forward, reverse
        sizes = np.array([len(c) for c in context.children], dtype=np.int64)
        self.offsets = np.r_[0, np.cumsum(sizes)]
        self.children = np.array(
            [c for cs in context.children for c in cs], dtype=np.int64
        )
        self.reverse_order = [
            c for cs in reversed(context.children) for c in reversed(cs)
        ]
        self.degree = max(1, int(sizes.max(initial=0)))
        self.outside = self.prefix = self.suffix = None
        self.empty = np.empty((0, 0, 0))

    def transitions(self, model, lengths):
        """Construct checked transitions without repeated small NumPy dispatch."""
        from toytree.infer.src.search._sequence_nni_backend import compiled_transitions

        return compiled_transitions(model, lengths[:-1], np.ones(1))[:, 0]

    def evaluate(
        self,
        context,
        lengths,
        gradient,
        model_derivatives,
        pattern_weights,
        forward,
        capture,
    ):
        """Keep the reference forward-buffer and category-capture contract."""
        context.evaluations += 1
        context.model_scores = None
        if forward is None:
            partials = context._partials
            save = gradient or capture is not None
            if save and context._contributions is None:
                context._contributions = np.empty_like(partials)
            contributions = context._contributions if save else self.empty
            transitions = context._transitions(lengths)
            rootprob, site = self.forward(
                partials,
                context._logscale,
                contributions,
                transitions,
                self.offsets,
                self.children,
                context.ntips,
                context.model._pi,
                context.unknown,
                save,
            )
            if capture is not None:
                capture.append(
                    (partials.copy(), contributions.copy(), transitions, rootprob, site)
                )
        else:
            partials, contributions, transitions, rootprob, site = forward
        if not gradient or (pattern_weights is None and not np.isfinite(site).all()):
            return site, None
        if self.outside is None:
            self.outside = np.empty_like(context._partials)
            self.prefix = np.empty((self.degree, len(context.counts), 4))
            self.suffix = np.empty((len(context.counts), 4))
        counts = context.counts if pattern_weights is None else pattern_weights
        scores, sensitivities = self.reverse(
            partials,
            contributions,
            transitions,
            context.model._q @ transitions,
            self.offsets,
            self.children,
            context.model._pi,
            counts,
            context.unknown,
            self.outside,
            self.prefix,
            self.suffix,
            model_derivatives is not None,
        )
        if model_derivatives is not None:
            dq, dpi = model_derivatives
            active = (counts > 0) & ~context.unknown
            root_score = np.zeros((len(counts), len(dpi)))
            np.divide(
                partials[-1] @ dpi.T,
                rootprob[:, None],
                out=root_score,
                where=active[:, None],
            )
            context.model_scores = counts @ root_score
            derivatives = context._transition_derivatives(lengths, dq)
            for child in self.reverse_order:
                context.model_scores += np.einsum(
                    "ij,kij->k", sensitivities[child], derivatives[child]
                )
        return site, scores
