"""Four-state vector pruning with ordered arithmetic and adaptive fallback."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_pruning_numba import (
    forward as scalar_forward,
)
from toytree.infer.src.likelihood._sequence_pruning_vector_numba import update


@njit(cache=True, fastmath=False, error_model="numpy")
def _forward_scaled(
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
    start_parent=0,
):
    """Scale the remaining postorder nodes, preserving completed descendants.

    A nonzero start is an internal index reached by adaptive pruning. Its
    descendants already have valid partials, log scales, and contributions.
    Reset the incomplete parent and every later node, but retain that prefix.
    The default still performs a complete scaled evaluation.
    """
    n, m, _ = partials.shape
    if start_parent == 0:
        logs[:] = 0.0
    for parent in range(max(ntips, start_parent), n):
        logs[parent, :] = 0.0
        partials[parent, :, :] = 1.0
        for pos in range(offsets[parent], offsets[parent + 1]):
            child = children[pos]
            columns = (
                transitions[child, 0, 0],
                transitions[child, 1, 0],
                transitions[child, 2, 0],
                transitions[child, 3, 0],
                transitions[child, 0, 1],
                transitions[child, 1, 1],
                transitions[child, 2, 1],
                transitions[child, 3, 1],
                transitions[child, 0, 2],
                transitions[child, 1, 2],
                transitions[child, 2, 2],
                transitions[child, 3, 2],
                transitions[child, 0, 3],
                transitions[child, 1, 3],
                transitions[child, 2, 3],
                transitions[child, 3, 3],
            )
            for site in range(m):
                update(
                    partials,
                    contributions,
                    parent,
                    child,
                    site,
                    save_contributions,
                    columns,
                )
                maximum = 0.0
                for state in range(4):
                    maximum = max(maximum, partials[parent, site, state])
                divisor = maximum if maximum > 0 else 1.0
                for state in range(4):
                    partials[parent, site, state] /= divisor
                logs[parent, site] += logs[child, site] + np.log(maximum)
    rootprob = np.empty(m)
    site_logs = np.empty(m)
    for site in range(m):
        value = 0.0
        for state in range(4):
            value += partials[n - 1, site, state] * pi[state]
        rootprob[site] = value
        site_logs[site] = 0.0 if unknown[site] else logs[n - 1, site] + np.log(value)
    return rootprob, site_logs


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
    if partials.strides[2] != 8 or (
        save_contributions and contributions.strides[2] != 8
    ):
        return scalar_forward(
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
    for parent in range(ntips, n):
        partials[parent, :, :] = 1.0
        for pos in range(offsets[parent], offsets[parent + 1]):
            child = children[pos]
            columns = (
                transitions[child, 0, 0],
                transitions[child, 1, 0],
                transitions[child, 2, 0],
                transitions[child, 3, 0],
                transitions[child, 0, 1],
                transitions[child, 1, 1],
                transitions[child, 2, 1],
                transitions[child, 3, 1],
                transitions[child, 0, 2],
                transitions[child, 1, 2],
                transitions[child, 2, 2],
                transitions[child, 3, 2],
                transitions[child, 0, 3],
                transitions[child, 1, 3],
                transitions[child, 2, 3],
                transitions[child, 3, 3],
            )
            for site in range(m):
                update(
                    partials,
                    contributions,
                    parent,
                    child,
                    site,
                    save_contributions,
                    columns,
                )
                maximum = 0.0
                for state in range(4):
                    if 0 < partials[parent, site, state] < 1e-64:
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
                            parent,
                        )
                    maximum = max(maximum, partials[parent, site, state])
                logs[parent, site] += logs[child, site]
                if maximum < 1e-32:
                    divisor = maximum if maximum > 0 else 1.0
                    for state in range(4):
                        partials[parent, site, state] /= divisor
                    logs[parent, site] += np.log(maximum)
    rootprob = np.empty(m)
    site_logs = np.empty(m)
    for site in range(m):
        value = 0.0
        for state in range(4):
            value += partials[n - 1, site, state] * pi[state]
        rootprob[site] = value
        site_logs[site] = 0.0 if unknown[site] else logs[n - 1, site] + np.log(value)
    return rootprob, site_logs
