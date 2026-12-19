"""Previous NumPy directional-message construction."""

import numpy as np

from toytree.infer.src._sequence_nni import _normalize


def _message(self, node, excluded):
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
        contribution = partial @ self.transition(length).transpose(0, 2, 1)
        values, normalizer = _normalize(values * contribution)
        with np.errstate(divide="ignore"):
            logs += scale + np.log(normalizer)
    self.messages[node, excluded] = values, logs
