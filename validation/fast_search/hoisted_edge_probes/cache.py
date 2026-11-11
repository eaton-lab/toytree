"""Prototype: prepare immutable probe arguments once per fixed edge."""
import numpy as np
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood


class HoistedEdgeLikelihood(FixedEdgeLikelihood):
    def objective(self, group, length):
        if self.context._workspace is not None and len(self.groups[group][1]) == 1:
            from toytree.infer.src.likelihood._sequence_edge_numba import objective
            if not hasattr(self, '_complete_probe_data'):
                self._complete_probe_data = {}
            if group not in self._complete_probe_data:
                edges = [cat[self.representatives[group]] for cat in self.categories]
                factors = tuple(tuple(edge[i] for edge in edges) for i in range(3))
                model = self.model
                self._complete_probe_data[group] = (
                    *factors, np.asarray(self.mixture.rates), np.asarray(self.mixture.weights),
                    model._eigenvalues, model._eigenvectors, model._pi,
                    self.context.counts, self.context.unknown, self.context.nsites,
                )
            value = objective(length, *self._complete_probe_data[group])
            if not np.isnan(value):
                self.context.evaluations += len(self.mixture.rates)
                return value
        return -float(self.context.counts @ self.evaluate(group, length)) / self.context.nsites
