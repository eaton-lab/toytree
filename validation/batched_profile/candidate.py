"""Experimental objective replacement; multi-edge allocations use the reference."""

import numpy as np

from validation.inference_cleanup.import_snapshot import load_snapshot
FixedEdgeLikelihood = load_snapshot('validation.batched_profile.reference_edge').FixedEdgeLikelihood

from .kernel import objective as compiled

original = FixedEdgeLikelihood.objective


def objective(self, group, length):
    """Reuse the original cached positive-state factors without copying arrays."""
    if self.context._workspace is None or len(self.groups[group][1]) > 1:
        return original(self, group, length)
    if not hasattr(self, "_probe_data"):
        self._probe_data = {}
    if group not in self._probe_data:
        edges = [cat[self.representatives[group]] for cat in self.categories]
        self._probe_data[group] = tuple(
            tuple(edge[i] for edge in edges) for i in range(3)
        )
    model = self.model
    value = compiled(
        length,
        *self._probe_data[group],
        np.asarray(self.mixture.rates),
        np.asarray(self.mixture.weights),
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
        self.context.counts,
        self.context.unknown,
        self.context.nsites,
    )
    if np.isnan(value):
        return original(self, group, length)
    self.context.evaluations += len(self.mixture.rates)
    return value
