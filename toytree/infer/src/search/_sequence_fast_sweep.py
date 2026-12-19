"""Private whole-tree coordinate refinement on a persistent NNI cache.

These bounded sweeps are intermediate search work, not an optimality certificate.
Only a successfully verified final fit may be exposed as a public search result.
"""

import numpy as np

from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions
from toytree.infer.src.search._sequence_sweep_numba import change, ensure, sweep
from toytree.utils import ToytreeError


class CacheSweep:
    """Reuse compiled work arrays across rounds without encoding or ToyTree copies."""

    def __init__(self, cache):
        self.cache = cache
        edges = len(cache.state.nodes) - 1
        shape = (2 * edges, len(cache.mixture.rates), len(cache.counts))
        self.state = (
            np.full((2 * edges, 2), -1, dtype=np.int64),  # dependencies
            np.zeros(2 * edges, dtype=np.int64),
            np.full((2 * edges, 2), -1, dtype=np.int64),  # downstream
            np.zeros(2 * edges, dtype=np.int64),
            np.empty(2 * edges, dtype=np.int64),  # origins
            np.array([cache.leaves[i] for i in range(len(cache.leaves))]),
            np.empty((*shape, 4)),
            np.empty(shape),
            np.ones(2 * edges, dtype=np.bool_),
            np.empty((edges, len(cache.mixture.rates), 4, 4)),
            np.ones(edges, dtype=np.bool_),
            np.empty(edges),
            np.empty(8 * edges + 4, dtype=np.int64),
        )
        model = cache.model
        self.constants = (
            np.asarray(cache.mixture.rates),
            np.asarray(cache.mixture.weights),
            model._eigenvalues,
            model._eigenvectors,
            model._pi,
            model._q,
            model._q @ model._q,
            cache.counts,
            cache.unknown,
            cache.nsites,
        )
        self.order = np.arange(edges, dtype=np.int64)

    def prepare(self):
        """Refresh graph dependencies and seed buffers with retained messages."""
        cache = self.cache
        cache._assert_current()
        if cache.state._trial:
            raise ToytreeError("Global refinement requires a committed NNI state.")
        edges = [
            (u, int(v))
            for u in range(len(cache.state.nodes))
            for v in cache.state.neighbors(u)
            if u < v
        ]
        if any(
            len(cache.state.neighbors(u)) > 3 for u in range(len(cache.state.nodes))
        ):
            raise ToytreeError("Fast coordinate sweeps require binary trees.")
        self.edges = edges
        directions = {}
        (
            deps,
            degree,
            downstream,
            ndown,
            origins,
            _,
            values,
            scales,
            valid,
            matrices,
            mvalid,
            lengths,
            _,
        ) = self.state
        deps.fill(-1)
        downstream.fill(-1)
        degree.fill(0)
        ndown.fill(0)
        valid.fill(True)
        mvalid.fill(True)
        for idx, (u, v) in enumerate(edges):
            directions[u, v] = 2 * idx
            directions[v, u] = 2 * idx + 1
            origins[2 * idx : 2 * idx + 2] = (u, v)
            lengths[idx] = cache.state.length(u, v)
            matrices[idx] = cache.transition(lengths[idx])
            for direction, key in ((2 * idx, (u, v)), (2 * idx + 1, (v, u))):
                values[direction], scales[direction] = cache.messages[key]
        for (u, v), idx in directions.items():
            for other in cache.state.neighbors(u):
                if other != v:
                    dep = directions[int(other), u]
                    deps[idx, degree[idx]] = dep
                    degree[idx] += 1
                    downstream[dep, ndown[dep]] = idx
                    ndown[dep] += 1

    def score(self):
        """Join one edge after refreshing its two required messages."""
        for direction in (0, 1):
            if ensure(direction, self.state, self.constants):
                raise ToytreeError("Fast coordinate messages lost precision.")
        values, scales, lengths = self.state[6], self.state[7], self.state[11]
        if not self.state[10][0]:
            matrices, status = checked_transitions(
                np.array([lengths[0]]),
                *self.constants[:1],
                self.constants[2],
                self.constants[3],
                self.constants[4],
            )
            if status:
                raise ToytreeError("Fast coordinate transition lost precision.")
            self.state[9][0] = matrices[0]
            self.state[10][0] = True
        transition = self.state[9][0]
        probability = np.sum(
            values[0]
            * (values[1] @ transition.transpose(0, 2, 1))
            * self.cache.model._pi,
            axis=-1,
        )
        with np.errstate(divide="ignore"):
            site = self.cache.marginalize(np.log(probability) + scales[0] + scales[1])
        score = float(site @ self.cache.counts)
        if not np.isfinite(score):
            raise ToytreeError("Fast coordinate likelihood is not finite.")
        return score

    def refine(self, upper, max_sweeps=5):
        """Charge all attempted scalar work, including failed score refreshes."""
        self.evaluations = 0
        try:
            return self._refine(upper, max_sweeps)
        except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            exc.evaluations = self.evaluations
            raise

    def _refine(self, upper, max_sweeps):
        """Refine, then atomically synchronize lengths and directional messages."""
        if not np.isfinite(upper) or upper <= 0:
            raise ToytreeError(
                "Fast coordinate upper bound must be finite and positive."
            )
        if (
            isinstance(max_sweeps, bool)
            or not isinstance(max_sweeps, int)
            or max_sweeps < 1
        ):
            raise ToytreeError("max_sweeps must be a positive integer.")
        self.prepare()
        lengths = self.state[11]
        if (lengths > upper).any():
            raise ToytreeError("Existing lengths exceed the coordinate bound.")
        score = initial = self.score()
        evaluations = 0
        for iteration in range(max_sweeps):
            previous = lengths.copy()
            count, status = sweep(self.order, upper, self.state, self.constants)
            evaluations += count
            self.evaluations = evaluations
            if status:
                error = ToytreeError("Fast coordinate sweep lost numerical precision.")
                error.evaluations = evaluations
                raise error
            proposed = self.score()
            if proposed < score:
                for edge, length in enumerate(previous):
                    change(edge, length, self.state)
                break
            improvement = (proposed - score) / max(abs(proposed), np.finfo(float).tiny)
            score = proposed
            if improvement <= 1e-8:
                break
        for direction in range(len(self.state[4])):
            if ensure(direction, self.state, self.constants):
                raise ToytreeError("Fast coordinate message refresh lost precision.")
        # Prepare independently owned data before committing any source changes.
        values, scales = self.state[6], self.state[7]
        messages, transitions, slots = {}, {}, []
        graph = self.cache.state
        for idx, (u, v) in enumerate(self.edges):
            messages[u, v] = (values[2 * idx].copy(), scales[2 * idx].copy())
            messages[v, u] = (values[2 * idx + 1].copy(), scales[2 * idx + 1].copy())
            transitions[float(lengths[idx])] = self.state[9][idx].copy()
            slots.extend(((u, graph._slot(u, v)), (v, graph._slot(v, u))))
        rows, columns = np.asarray(slots).T
        graph._lengths[rows, columns] = np.repeat(lengths, 2)
        graph.version += 1
        self.cache._version = graph.version
        self.cache.messages, self.cache.transitions = messages, transitions
        return dict(
            log_likelihood=score,
            initial_log_likelihood=initial,
            evaluations=evaluations,
            sweeps=iteration + 1,
        )
