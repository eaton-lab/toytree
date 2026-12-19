"""Optional node-major pruning kernels with reusable, explicitly owned buffers."""

import numpy as np
from numba import njit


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
    tip_codes,
    start_parent=0,
):
    """Scale the remaining postorder nodes, preserving completed descendants.

    A nonzero start is an internal index reached by adaptive pruning. Its
    descendants already have valid partials, log scales, and contributions.
    Reset the incomplete parent and every later node, but retain that prefix.
    The default still performs a complete scaled evaluation.
    """
    n, m, _ = partials.shape
    tip_lookup = np.empty((16, 4))
    if start_parent == 0:
        logs[:] = 0.0
    for parent in range(max(ntips, start_parent), n):
        logs[parent, :] = 0.0
        partials[parent, :, :] = 1.0
        for pos in range(offsets[parent], offsets[parent + 1]):
            child = children[pos]
            if child < ntips:
                for code in range(16):
                    for state in range(4):
                        value = 0.0
                        for other in range(4):
                            indicator = 1.0 if code & (1 << other) else 0.0
                            value += indicator * transitions[child, state, other]
                        tip_lookup[code, state] = value
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    if child < ntips:
                        value = tip_lookup[tip_codes[child, site], state]
                    else:
                        value = 0.0
                        for other in range(4):
                            value += (
                                partials[child, site, other]
                                * transitions[child, state, other]
                            )
                    if save_contributions:
                        contributions[child, site, state] = value
                    partials[parent, site, state] *= value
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
    tip_codes,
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
    tip_lookup = np.empty((16, 4))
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
                tip_codes,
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
                        tip_codes,
                    )
    logs[:] = 0.0
    for parent in range(ntips, n):
        partials[parent, :, :] = 1.0
        for pos in range(offsets[parent], offsets[parent + 1]):
            child = children[pos]
            if child < ntips:
                for code in range(16):
                    for state in range(4):
                        value = 0.0
                        for other in range(4):
                            indicator = 1.0 if code & (1 << other) else 0.0
                            value += indicator * transitions[child, state, other]
                        tip_lookup[code, state] = value
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    if child < ntips:
                        value = tip_lookup[tip_codes[child, site], state]
                    else:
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
                            tip_codes,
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


