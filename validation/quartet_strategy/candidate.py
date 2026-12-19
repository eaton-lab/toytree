"""Inject the prototype into the existing fully verified local fitting path.

Single-threaded experiment only: restore the SciPy entry point even on failure.
No audit or candidate screening checks are removed.
"""

import numpy as np
from scipy.optimize import OptimizeResult

from toytree.infer.src.search import _sequence_nni as module

from .kernel import sweep

REFERENCE = module.LocalNNI.fit
SCIPY = module.minimize
COUNTERS = {}


def fit(self, max_length, max_iter, tol):
    """Compare compiled coordinate optimization under unchanged verification."""
    def solver(fun, x0, **kwargs):
        if kwargs["method"] != "L-BFGS-B":
            COUNTERS["fallbacks"] = COUNTERS.get("fallbacks", 0) + 1
            return SCIPY(fun, x0, **kwargs)
        cache, model = self.cache, self.cache.model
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
        x, evaluations, status = sweep(
            tuple(self.sides),
            self.logs,
            np.asarray(self.order),
            x0,
            max_length,
            min(8, max_iter),
            constants,
        )
        COUNTERS["scalar_evaluations"] = (
            COUNTERS.get("scalar_evaluations", 0) + evaluations
        )
        value, grad = fun(x)
        projected = grad.copy()
        projected[(x <= 1e-8) & (grad > 0)] = 0
        projected[(x >= max_length - 1e-8) & (grad < 0)] = 0
        if status or not np.isfinite(value) or value > fun(x0)[0] + 1e-12:
            x = x0
        elif np.max(np.abs(projected)) <= max(1e-5, 10 * tol):
            COUNTERS["coordinate_successes"] = (
                COUNTERS.get("coordinate_successes", 0) + 1
            )
            return OptimizeResult(
                x=x, fun=value, jac=grad, success=True, message="coordinate convergence"
            )
        COUNTERS["polishes"] = COUNTERS.get("polishes", 0) + 1
        return SCIPY(fun, x, **kwargs)

    module.minimize = solver
    try:
        return REFERENCE(self, max_length, max_iter, tol)
    finally:
        module.minimize = SCIPY


def screened_fit(self, max_length, max_iter, tol):
    """Experimental heuristic: one sweep screens losers; audit promising fits.

    A below-incumbent value is NOT an upper bound on optimized likelihood.
    This can miss improvements, so it is not a certified neighborhood search.
    """
    cache, model = self.cache, self.cache.model
    cache._assert_current()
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
    x, evaluations, status = sweep(
        tuple(self.sides),
        self.logs,
        np.asarray(self.order),
        self.start,
        max_length,
        1,
        constants,
    )
    self.evaluations += evaluations
    COUNTERS["screen_scalar_evaluations"] = (
        COUNTERS.get("screen_scalar_evaluations", 0) + evaluations
    )
    score = self.evaluate(x, False)[0]
    incumbent = cache.edge_loglikelihood(self.u, self.v) @ cache.counts
    if not status and np.isfinite(score) and score < incumbent - 1e-6:
        COUNTERS["screened"] = COUNTERS.get("screened", 0) + 1
        return x, score
    COUNTERS["escalated"] = COUNTERS.get("escalated", 0) + 1
    # Preserve the reference initial state; do not silently change its basin.
    return REFERENCE(self, max_length, max_iter, tol)
