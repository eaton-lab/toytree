"""Own an indexed working cache for the optional compiled coordinate fitter."""

import numpy as np

from toytree.infer.src.distance.sequence_likelihood import _INDICATORS
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_sweep_numba import sweep
from toytree.utils import ToytreeError


class ArraySweep:
    """Retain one working copy of directional buffers for an eligible topology."""

    def __init__(self, tree, context, lengths):
        graph = NNIState(tree)
        edges = tree.nnodes - 1
        directions = {}
        origins = np.empty(2 * edges, dtype=np.int64)
        for node in tree[:-1]:
            u, v = node.idx, node.up.idx
            directions[u, v] = 2 * u
            directions[v, u] = 2 * u + 1
            origins[2 * u : 2 * u + 2] = u, v
        deps = np.full((2 * edges, 2), -1, dtype=np.int64)
        downstream = deps.copy()
        degree = np.zeros(2 * edges, dtype=np.int64)
        ndown = degree.copy()
        for (u, v), index in directions.items():
            for w in graph.neighbors(u):
                if w != v:
                    dep = directions[int(w), u]
                    deps[index, degree[index]] = dep
                    degree[index] += 1
                    downstream[dep, ndown[dep]] = index
                    ndown[dep] += 1
        rates = np.asarray(context.rate_mixture.rates)
        indicators = np.vstack([_INDICATORS, np.ones(4)])
        leaves = indicators[context.patterns[:, : tree.ntips].T]
        model = context.model
        self.constants = (
            rates,
            np.asarray(context.rate_mixture.weights),
            model._eigenvalues,
            model._eigenvectors,
            model._pi,
            model._q,
            model._q @ model._q,
            context.counts,
            context.unknown,
            context.nsites,
        )
        shape = (2 * edges, len(rates), len(context.counts))
        self.state = (
            deps,
            degree,
            downstream,
            ndown,
            origins,
            leaves,
            np.empty((*shape, 4)),
            np.empty(shape),
            np.zeros(2 * edges, dtype=np.bool_),
            np.empty((edges, len(rates), 4, 4)),
            np.zeros(edges, dtype=np.bool_),
            lengths,
            np.empty(8 * edges + 4, dtype=np.int64),
        )
        self.order = np.array(
            [n.idx for n in tree.traverse("preorder") if n.up], dtype=np.int64
        )

    def run(self, upper):
        """Perform one sweep, translating compiled precision failures."""
        count, status = sweep(self.order, upper, self.state, self.constants)
        if status:
            raise ToytreeError(
                "Transition probabilities lost numerical precision "
                "during coordinate sweep."
            )
        return count
