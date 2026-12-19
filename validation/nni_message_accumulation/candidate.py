"""Reuse the existing compiled, scaled directional contribution kernel."""

import numpy as np

from toytree.infer.src.likelihood._sequence_coordinate_numba import accumulate_message
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

reference = EdgeLikelihoodCache._message


def message(self, node, excluded):
    """Construct one message with compiled accumulation on the compiled backend."""
    if self._kernel is None:
        return reference(self, node, excluded)
    shape = (len(self.mixture.rates), len(self.counts), 4)
    values = (
        np.ones(shape)
        if node not in self.leaves
        else np.broadcast_to(self.leaves[node], shape).copy()
    )
    logs = np.zeros(shape[:2])
    for neighbor, length in self.state.edges(node):
        if neighbor == excluded:
            continue
        partial, scale = self.messages[neighbor, node]
        accumulate_message(values, logs, partial, scale, self.transition(length))
    self.messages[node, excluded] = values, logs
