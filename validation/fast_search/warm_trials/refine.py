"""Experimental starting lengths only: never reuse scores across model changes."""
import numpy as np
from toytree.utils import ToytreeError
from .kernel import refine


def make_refiner():
    seeds = {}
    stats = dict(reused=0, rejected=0, starts=0)

    def refine_local(local, max_length, incumbent):
        cache, model = local.cache, local.cache.model
        local._assert_current()
        version = cache.state.version
        saved = getattr(cache, '_seed_fingerprint', None)
        if saved is None or saved[0] != version:
            saved = (version, cache.state._adjacency.tobytes())
            cache._seed_fingerprint = saved
        key = (saved[1], local.u, local.v, tuple(local.clades), tuple(local.order))
        start = np.clip(local.start, 0.0, max_length)
        prior = seeds.get(key)
        stats['starts'] += 1
        if prior is not None:
            prior = np.clip(prior, 0.0, max_length)
            # Reevaluate both starts under current messages/model. Do not reuse
            # any score or derivative from the preceding scan.
            fresh_score = local.evaluate(start, False)[0]
            prior_score = local.evaluate(prior, False)[0]
            if np.isfinite(prior_score) and prior_score >= fresh_score:
                start = prior
                stats['reused'] += 1
            else:
                stats['rejected'] += 1
        output = start.copy()
        constants = (np.asarray(cache.mixture.rates), np.asarray(cache.mixture.weights),
                     model._eigenvalues, model._eigenvectors, model._pi, model._q,
                     model._q @ model._q, cache.counts, cache.unknown, cache.nsites)
        values, score, calls, status, sweeps = refine(tuple(local.sides), local.logs,
            np.asarray(local.order), start, max_length, incumbent, constants, output)
        local.evaluations += calls
        if status or not np.isfinite(score):
            raise ToytreeError('Warm local refinement lost numerical precision.')
        seeds[key] = output
        return values, score, sweeps
    return refine_local, stats
