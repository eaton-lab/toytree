"""Bound the preparation cache to the one edge currently being verified."""
import numpy as np
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src.likelihood._sequence_edge_numba import objective as single_objective
from .kernel import objective, prepare


class PreparedEdgeLikelihood(FixedEdgeLikelihood):
    def objective(self, group, length):
        if self.context._workspace is not None and len(self.groups[group][1]) == 1:
            if getattr(self, '_active_probe_group', None) != group:
                edges = [cat[self.representatives[group]] for cat in self.categories]
                factors = tuple(tuple(edge[i] for edge in edges) for i in range(3))
                model = self.model
                arguments = (*factors, np.asarray(self.mixture.rates), np.asarray(self.mixture.weights),
                             model._eigenvalues, model._eigenvectors, model._pi,
                             self.context.counts, self.context.unknown, self.context.nsites)
                self._active_probe_arguments = arguments
                self._active_probe_scales = prepare(factors[2], arguments[4]) if len(self.mixture.rates) > 1 else None
                self._active_probe_group = group
            args = self._active_probe_arguments
            value = (objective(length, *args, *self._active_probe_scales)
                     if self._active_probe_scales is not None else single_objective(length, *args))
            if not np.isnan(value):
                self.context.evaluations += len(self.mixture.rates)
                return value
        return -float(self.context.counts @ self.evaluate(group, length)) / self.context.nsites
