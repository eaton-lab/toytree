"""Fixed-factor scalar probes for compiled local NNI verification."""

import numpy as np

from toytree.infer.src.likelihood._sequence_coordinate_numba import prepare_edge
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
from toytree.infer.src.search._sequence_nni_probe_numba import probe_value
from toytree.utils import ToytreeError


def _normalized(values):
    """Normalize partials without replacing impossible observations."""
    scale = values.max(axis=-1)
    with np.errstate(divide="ignore"):
        logs = np.log(scale)
    return values / np.where(scale > 0, scale, 1)[..., None], logs


class LocalProbeCache:
    """Snapshot factors for single-edge probes at one fixed candidate optimum.

    Analytical scores still come from the complete local kernel. Numerical
    probes use separately factored scalar likelihoods, checked against that
    complete kernel at every edge's baseline. Multi-edge changes fall back.
    """

    def __init__(self, local, lengths, baseline):
        self.local = local
        self.lengths = lengths.copy()
        self.baseline = baseline
        cache = local.cache
        cache._assert_current()
        model = cache.model
        rates = np.asarray(cache.mixture.rates)
        matrices = compiled_transitions(model, lengths, rates)
        contributions = [
            s @ p.transpose(0, 2, 1) for s, p in zip(local.sides, matrices)
        ]
        a, b, c, d = local.order
        left, ls = _normalized(contributions[a] * contributions[b])
        right, rs = _normalized(contributions[c] * contributions[d])
        across_right = right @ matrices[4].transpose(0, 2, 1)
        across_left = left @ matrices[4].transpose(0, 2, 1)
        factors = {}
        for target, other, across, scale in (
            (a, b, across_right, rs),
            (b, a, across_right, rs),
            (c, d, across_left, ls),
            (d, c, across_left, ls),
        ):
            complement, extra = _normalized(contributions[other] * across)
            factors[target] = (
                local.sides[target],
                complement,
                local.logs + scale + extra,
            )
        factors[4] = (left, right, local.logs + ls + rs)
        sqrt_pi = np.sqrt(model._pi)
        zeros = np.zeros_like(local.logs)
        constants = (
            rates,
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
        self.data = []
        full_baseline = None
        for index in range(5):
            lside, rside, logs = factors[index]
            coeff, scales = prepare_edge(
                lside, rside, logs, zeros, sqrt_pi, model._eigenvectors
            )
            data = (coeff, scales, lside, rside, *constants)
            observed = probe_value(lengths[index], data)
            local.evaluations += 1
            if not np.isfinite(observed) or abs(observed - baseline) > 1e-10:
                # An ill-conditioned factorization must not change which fits
                # are accepted: keep the complete scorer for this edge. Check
                # the caller's baseline independently before any fallback.
                if full_baseline is None:
                    full_baseline = -local.evaluate(lengths, False)[0] / cache.nsites
                if (
                    not np.isfinite(full_baseline)
                    or abs(full_baseline - baseline) > 1e-10
                ):
                    raise ToytreeError(
                        "Local NNI probe baseline disagrees with complete likelihood."
                    )
                data = None
            self.data.append(data)

    def objective(self, values, jac=False):
        """Evaluate one changed edge; keep complete evaluation for other requests."""
        self.local.cache._assert_current()
        if not np.isfinite(values).all() or (values < 0).any():
            raise ToytreeError("Rate-scaled lengths must be finite and nonnegative.")
        changed = np.flatnonzero(values != self.lengths)
        unsafe = len(changed) == 1 and (
            values[changed[0]] <= 1e-8 or self.data[changed[0]] is None
        )
        if jac or len(changed) > 1 or unsafe:
            score, gradient = self.local.evaluate(values, jac)
            mean = -score / self.local.cache.nsites
            if jac:
                return mean, (
                    np.zeros(5)
                    if gradient is None
                    else -gradient / self.local.cache.nsites
                )
            return mean
        self.local.evaluations += 1
        if not len(changed):
            return self.baseline
        index = changed[0]
        value = probe_value(values[index], self.data[index])
        if np.isnan(value):
            raise ToytreeError("Local NNI probe lost numerical precision.")
        return value
