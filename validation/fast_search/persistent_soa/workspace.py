"""Prototype: keep state-major storage throughout a pruning context's lifetime."""
import numpy as np
from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace
from .kernel import forward as candidate

original_init = PruningWorkspace.__init__


def initialize(self, context, forward, reverse):
    storage = np.empty((context._partials.shape[0], 4, context._partials.shape[1]))
    storage[:context.ntips] = context._partials[:context.ntips].transpose(0, 2, 1)
    context._partials = storage.transpose(0, 2, 1)
    original_init(self, context, candidate, reverse)
