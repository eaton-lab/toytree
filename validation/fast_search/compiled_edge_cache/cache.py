"""Prototype cache constructor with the original probe and group behavior."""
import numpy as np
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src.models.site_rates import _scaled_lengths
from .kernel import factors


class CompiledCache(FixedEdgeLikelihood):
    def __init__(self, context, lengths, groups, allocations=None):
        if context._workspace is None:
            super().__init__(context,lengths,groups,allocations)
            return
        self.context = context
        self.model = context.model
        self.mixture = context.rate_mixture
        self.representatives = [indices[0] for _,indices in groups]
        self.lengths = lengths.copy()
        self.groups = groups
        self.allocations = allocations
        self.categories = []
        wanted = {indices[0] for _,indices in groups if len(indices)==1}
        if not wanted:
            return
        workspace = context._workspace
        for rate in self.mixture.rates:
            scaled = _scaled_lengths(lengths,rate)
            context._evaluate_category(scaled)
            transitions = context._transitions(scaled)
            left,logs = factors(context._partials,context._logscale,transitions,
                workspace.offsets,workspace.children,self.model._pi)
            self.categories.append({child:(left[child],context._partials[child].copy(),logs[child])
                                    for child in wanted})
