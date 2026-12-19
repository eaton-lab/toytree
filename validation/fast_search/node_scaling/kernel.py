"""Prototype: resume adaptive pruning after a locally scaled parent."""
import numpy as np
from numba import njit
from toytree.infer.src.likelihood._sequence_pruning_numba import _forward_scaled

@njit(cache=True, fastmath=False, error_model="numpy")
def scale_parent(partials, logs, contributions, transitions, offsets, children,
                 parent, save_contributions):
    m = partials.shape[1]
    fragile = False
    logs[parent, :] = 0.0
    partials[parent, :, :] = 1.0
    for pos in range(offsets[parent], offsets[parent+1]):
        child = children[pos]
        for site in range(m):
            maximum = 0.0
            for state in range(4):
                value = 0.0
                for other in range(4):
                    value += partials[child, site, other] * transitions[child, state, other]
                if save_contributions:
                    contributions[child, site, state] = value
                partials[parent, site, state] *= value
                maximum = max(maximum, partials[parent, site, state])
            divisor = maximum if maximum > 0 else 1.0
            for state in range(4):
                partials[parent, site, state] /= divisor
                if 0 < partials[parent, site, state] < 1e-64:
                    fragile = True
            logs[parent, site] += logs[child, site] + np.log(maximum)
    return fragile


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
    calculation at the current parent as soon as a smaller positive partial
    appears, before that value propagates. Completed descendants remain valid
    and need not be recomputed. Tiny transition probabilities or priors bypass this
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
    unsafe = np.zeros(n, dtype=np.bool_)
    for parent in range(ntips, n):
        restart = False
        for pos in range(offsets[parent], offsets[parent + 1]):
            restart = restart or unsafe[children[pos]]
        if restart:
            unsafe[parent] = scale_parent(partials, logs, contributions, transitions,
                offsets, children, parent, save_contributions)
            continue
        partials[parent, :, :] = 1.0
        for pos in range(offsets[parent], offsets[parent + 1]):
            child = children[pos]
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    value = 0.0
                    for other in range(4):
                        value += (
                            partials[child, site, other]
                            * transitions[child, state, other]
                        )
                    if save_contributions:
                        contributions[child, site, state] = value
                    partials[parent, site, state] *= value
                    if 0 < partials[parent, site, state] < 1e-64:
                        restart = True
                        break
                    maximum = max(maximum, partials[parent, site, state])
                if restart:
                    break
                logs[parent, site] += logs[child, site]
                if maximum < 1e-32:
                    divisor = maximum if maximum > 0 else 1.0
                    for state in range(4):
                        partials[parent, site, state] /= divisor
                    logs[parent, site] += np.log(maximum)
            if restart:
                break
        if restart:
            unsafe[parent] = scale_parent(partials, logs, contributions, transitions,
                offsets, children, parent, save_contributions)
    rootprob = np.empty(m)
    site_logs = np.empty(m)
    for site in range(m):
        value = 0.0
        for state in range(4):
            value += partials[n - 1, site, state] * pi[state]
        rootprob[site] = value
        site_logs[site] = 0.0 if unknown[site] else logs[n - 1, site] + np.log(value)
    return rootprob, site_logs

