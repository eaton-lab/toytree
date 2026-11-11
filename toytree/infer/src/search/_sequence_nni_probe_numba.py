"""Value-only compiled likelihoods for independent local edge probes."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def probe_value(length, data):
    """Evaluate a scalar likelihood without calculating analytical derivatives."""
    (
        coeff,
        scales,
        left,
        right,
        rates,
        weights,
        eigen,
        vectors,
        pi,
        _q,
        _q2,
        counts,
        unknown,
        nsites,
    ) = data
    for rate in rates:
        scaled = length * rate
        if not np.isfinite(scaled) or scaled < 0:
            return np.nan
    decay = np.exp(length * rates[:, None] * eigen[None, :])
    catlogs = np.empty(len(rates))
    matrices = np.empty((0, 0, 4, 4))
    total = 0.0
    for site in range(coeff.shape[1]):
        if unknown[site]:
            continue
        maximum = -np.inf
        for cat in range(len(rates)):
            probability = absolute = 0.0
            for state in range(4):
                value = coeff[cat, site, state] * decay[cat, state]
                probability += value
                absolute += abs(value)
            if probability <= 1e-8 * absolute:
                if matrices.shape[0] == 0:
                    matrices, status = checked_transitions(
                        np.array([length]), rates, eigen, vectors, pi
                    )
                    if status:
                        return np.nan
                probability = 0.0
                for i in range(4):
                    for j in range(4):
                        probability += (
                            left[cat, site, i] * right[cat, site, j] * pi[i]
                        ) * matrices[0, cat, i, j]
            catlogs[cat] = (
                scales[cat, site] + np.log(probability) + np.log(weights[cat])
            )
            maximum = max(maximum, catlogs[cat])
        if not np.isfinite(maximum):
            return np.inf
        if len(rates) == 1:
            total += counts[site] * catlogs[0]
        else:
            denominator = 0.0
            for cat in range(len(rates)):
                denominator += np.exp(catlogs[cat] - maximum)
            total += counts[site] * (maximum + np.log(denominator))
    return -total / nsites
