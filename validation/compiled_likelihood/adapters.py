"""Temporary benchmark routing; public methods and dependencies stay unchanged.

The context manager mutates class methods and is deliberately single-thread only.
It restores methods even on failure. Unsupported pruning paths use the reference.
"""

import inspect
import textwrap
from contextlib import contextmanager

import numpy as np

from toytree.infer.src.search import _sequence_nni as nni
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.utils import ToytreeError
from validation.inference_cleanup.import_snapshot import load_snapshot
frozen_nni = load_snapshot('validation.nni_engine.reference_nni')

REFERENCE_CATEGORY = _SequencePruning._evaluate_category
REFERENCE_LOCAL = nni.LocalNNI.evaluate


def transitions(model, lengths, rates):
    """Batch all five lengths/categories with the reference precision checks."""
    with np.errstate(over="ignore", invalid="ignore"):
        distances = np.asarray(lengths)[:, None] * np.asarray(rates)[None, :]
    if not np.isfinite(distances).all() or (distances < 0).any():
        raise ToytreeError("Rate-scaled lengths must be finite and nonnegative.")
    decay = np.exp(distances[..., None] * model._eigenvalues)
    vectors = model._eigenvectors
    matrices = (vectors * decay[..., None, :]) @ vectors.T
    matrices *= np.sqrt(model._pi[None, :] / model._pi[:, None])
    matrices[distances == 0] = np.eye(4)
    if (
        not np.isfinite(matrices).all()
        or matrices.min(initial=0) < -1e-10
        or not np.allclose(matrices.sum(axis=-1), 1, atol=1e-10)
    ):
        raise ToytreeError("Transition probabilities lost numerical precision.")
    np.maximum(matrices, 0, out=matrices)
    matrices /= matrices.sum(axis=-1)[..., None]
    return matrices


# Reuse the exact reference contraction code to isolate transition batching.
# Fail loudly if the reference changes instead of silently benchmarking a no-op.

source = textwrap.dedent(inspect.getsource(frozen_nni.LocalNNI.evaluate))
start = source.index("    matrices = []")
end = source.index("    contributions =", start)
source = (
    source[:start]
    + "    matrices = transitions(cache.model, lengths, rates)\n"
    + source[end:]
)
namespace = dict(vars(nni), transitions=transitions)
exec(compile(source, __file__, "exec"), namespace)
BATCH_LOCAL = namespace["evaluate"]


def compiled_category(
    self,
    lengths,
    gradient=False,
    model_derivatives=None,
    pattern_weights=None,
    forward=None,
    capture=None,
):
    """Route supported category evaluations through serial compiled pruning."""
    if model_derivatives is not None or forward is not None or capture is not None:
        return REFERENCE_CATEGORY(
            self,
            lengths,
            gradient,
            model_derivatives,
            pattern_weights,
            forward,
            capture,
        )
    from .kernels import prune

    if not hasattr(self, "_prototype_children"):
        sizes = np.array([len(x) for x in self.children], dtype=np.int64)
        self._prototype_offsets = np.r_[0, np.cumsum(sizes)]
        self._prototype_children = np.array(
            [c for cs in self.children for c in cs], dtype=np.int64
        )
    self.evaluations += 1
    p = self._transitions(lengths)
    counts = np.asarray(
        self.counts if pattern_weights is None else pattern_weights, dtype=float
    )
    site, score = prune(
        self._partials[: self.ntips],
        self._prototype_offsets,
        self._prototype_children,
        p,
        self.model._q @ p,
        self.model._pi,
        counts,
        self.unknown,
        gradient,
        self._partials,
        self._logscale,
    )
    self.model_scores = None
    if not gradient or (pattern_weights is None and not np.isfinite(site).all()):
        return site, None
    return site, score


def compiled_local(self, lengths, gradient=True):
    """Evaluate a five-edge neighborhood with the compiled category kernel."""
    from .kernels import local

    self.evaluations += 1
    cache = self.cache
    rates = np.asarray(cache.mixture.rates)
    p = transitions(cache.model, lengths, rates)
    dp = rates[None, :, None, None] * (cache.model._q @ p)
    if not hasattr(self, "_prototype_sides"):
        self._prototype_sides = np.array(self.sides)
    logs, gradients = local(
        self._prototype_sides,
        p,
        dp,
        cache.model._pi,
        np.asarray(self.order),
        self.logs,
        gradient,
    )
    site = cache.marginalize(logs)
    score = float(cache.counts @ site)
    if not gradient or not np.isfinite(score):
        return score, None
    responsibility = np.exp(
        logs + np.log(cache.mixture.weights)[:, None] - site[None, :]
    )
    responsibility[:, cache.unknown] = 0.0
    return score, np.einsum("ks,ksi,s->i", responsibility, gradients, cache.counts)


@contextmanager
def backend(mode):
    """Select reference, batch, pruning, local, or combined, for this process only."""
    if mode not in ("reference", "batch", "pruning", "local", "combined"):
        raise ValueError(mode)
    old_category, old_local = _SequencePruning._evaluate_category, nni.LocalNNI.evaluate
    try:
        _SequencePruning._evaluate_category = REFERENCE_CATEGORY
        nni.LocalNNI.evaluate = REFERENCE_LOCAL
        if mode in ("pruning", "combined"):
            _SequencePruning._evaluate_category = compiled_category
        if mode in ("local", "combined"):
            nni.LocalNNI.evaluate = compiled_local
        elif mode == "batch":
            nni.LocalNNI.evaluate = BATCH_LOCAL
        yield
    finally:
        _SequencePruning._evaluate_category, nni.LocalNNI.evaluate = (
            old_category,
            old_local,
        )
