"""Optional heuristic screening; no claim of a locally optimized rejected edge.

Promising and numerically problematic proposals retain the checked fitter.
A low score after one sweep is not an upper bound: this policy can miss moves.
"""

import numpy as np

from toytree.infer.src.search._sequence_quartet_numba import sweep_scored as sweep


def screen_candidate(local, max_length):
    """Return a finite below-incumbent candidate, or request full checked fitting."""
    cache, model = local.cache, local.cache.model
    cache._assert_current()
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
    values, evaluations, status, initial, score = sweep(
        tuple(local.sides),
        local.logs,
        np.asarray(local.order),
        start,
        max_length,
        1,
        constants,
    )
    local.evaluations += evaluations
    if (
        status
        or not np.isfinite(initial)
        or not np.isfinite(score)
        or not np.isfinite(values).all()
        or (values < 0).any()
        or (values > max_length).any()
    ):
        return None
    if not hasattr(cache, "_screen_incumbent"):
        cache._screen_incumbent = (
            cache.edge_loglikelihood(local.u, local.v) @ cache.counts
        )
    # Recheck close decisions with the original evaluator. The margin scales
    # with total log likelihood and does not change acceptance tolerances.
    margin = max(
        1e-8,
        64
        * np.finfo(float).eps
        * max(1.0, abs(initial), abs(score), abs(cache._screen_incumbent)),
    )
    if (
        abs(score - initial + 1e-9) < margin
        or abs(score - cache._screen_incumbent + 1e-6) < margin
    ):
        initial = local.evaluate(start, False)[0]
        score = local.evaluate(values, False)[0]
    if not np.isfinite(initial) or not np.isfinite(score) or score < initial - 1e-9:
        return None
    if np.isfinite(cache._screen_incumbent) and score < cache._screen_incumbent - 1e-6:
        return values, score
    return None
