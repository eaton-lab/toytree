"""Prototype: accumulate each parent pattern in a local vector."""
import numpy as np
from numba import njit
from toytree.infer.src.likelihood._sequence_pruning_numba import _forward_scaled

@njit(cache=True, fastmath=False, error_model="numpy")
def forward(
    partials,
    logs,
    contributions,
    transitions,
    offsets,
    children,
    ntips,
    pi,
    unknown,
    save_contributions,
):
    """Skip unnecessary scaling; retain the original path for fragile values.

    With positive inputs at least 1e-64, a four-state dot product followed
    by a partial product stays above 1e-192. Restart the original scaled
    calculation as soon as a smaller positive partial appears, before that
    value propagates. Tiny transition probabilities or priors bypass this
    fast path altogether. This threshold is not a likelihood tolerance.
    """
    n, m, _ = partials.shape
    for value in pi:
        if 0 < value < 1e-64:
            return _forward_scaled(
                partials,
                logs,
                contributions,
                transitions,
                offsets,
                children,
                ntips,
                pi,
                unknown,
                save_contributions,
            )
    for edge in range(transitions.shape[0]):
        for state in range(4):
            for other in range(4):
                value = transitions[edge, state, other]
                if 0 < value < 1e-64:
                    return _forward_scaled(
                        partials,
                        logs,
                        contributions,
                        transitions,
                        offsets,
                        children,
                        ntips,
                        pi,
                        unknown,
                        save_contributions,
                    )
    logs[:] = 0.0
    current = np.empty(4)
    for parent in range(ntips, n):
        for site in range(m):
            current[:] = 1.0
            log = 0.0
            for pos in range(offsets[parent], offsets[parent + 1]):
                child = children[pos]
                maximum = 0.0
                for state in range(4):
                    value = 0.0
                    for other in range(4):
                        value += partials[child, site, other] * transitions[child, state, other]
                    if save_contributions:
                        contributions[child, site, state] = value
                    current[state] *= value
                    if 0 < current[state] < 1e-64:
                        return _forward_scaled(partials, logs, contributions, transitions,
                                               offsets, children, ntips, pi, unknown,
                                               save_contributions)
                    maximum = max(maximum, current[state])
                log += logs[child, site]
                if maximum < 1e-32:
                    divisor = maximum if maximum > 0 else 1.0
                    for state in range(4):
                        current[state] /= divisor
                    log += np.log(maximum)
            partials[parent, site] = current
            logs[parent, site] = log
    rootprob = np.empty(m)
    site_logs = np.empty(m)
    for site in range(m):
        value = 0.0
        for state in range(4):
            value += partials[n - 1, site, state] * pi[state]
        rootprob[site] = value
        site_logs[site] = 0.0 if unknown[site] else logs[n - 1, site] + np.log(value)
    return rootprob, site_logs


