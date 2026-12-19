import numpy as np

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
        # Compute all edge contractions together, then retain edge addition order.
        edge_scores = np.einsum("eij,ekij->ek", sensitivities, derivatives)
        ordered = np.empty((len(self.reverse_order) + 1, len(dpi)))
        ordered[0] = context.model_scores
        ordered[1:] = edge_scores[self.reverse_order]
        np.cumsum(ordered, axis=0, out=ordered)
        context.model_scores = ordered[-1].copy()
    return site, scores
