"""Private fast NNI refinement; callers must verify any retained whole tree."""

import numpy as np

from toytree.utils import ToytreeError


def refine_local(local, max_length, incumbent):
    """Refine a cached quartet without claiming a verified optimization result."""
    from toytree.infer.src.search._sequence_fast_local_numba import refine

    cache, model = local.cache, local.cache.model
    local._assert_current()
    if not np.isfinite(max_length) or max_length <= 0:
        raise ToytreeError("Fast NNI max_length must be positive and finite.")
    if not np.isfinite(incumbent):
        raise ToytreeError("Fast NNI incumbent likelihood must be finite.")
    start = np.clip(local.start, 0.0, max_length)
    constants = (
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
    values, score, calls, status, sweeps = refine(
        tuple(local.sides),
        local.logs,
        np.asarray(local.order),
        start,
        max_length,
        incumbent,
        constants,
    )
    local.evaluations += calls
    if status or not np.isfinite(score):
        raise ToytreeError("Fast NNI coordinate refinement lost numerical precision.")
    return values, score, sweeps
