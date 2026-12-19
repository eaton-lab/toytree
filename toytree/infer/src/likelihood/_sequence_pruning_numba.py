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


@njit(cache=True, fastmath=False, error_model="numpy")
def reverse(
    partials,
    contributions,
    transitions,
    derivatives,
    offsets,
    children,
    pi,
    counts,
    unknown,
    outside,
    prefix,
    suffix,
    model_gradient,
):
    """Compute branch scores without allocating per-node pattern intermediates."""
    n, m, _ = partials.shape
    scores = np.zeros(n)
    sensitivities = np.zeros((n - 1 if model_gradient else 0, 4, 4))
    # Reuse normal-range reciprocals across states. Subnormal divisors
    # retain direct division so their reciprocal cannot overflow.
    context = np.empty(4)
    for site in range(m):
        outside[n - 1, site] = pi
    for parent in range(n - 1, -1, -1):
        begin, end = offsets[parent], offsets[parent + 1]
        if begin == end:
            continue
        prefix[0, :, :] = 1.0
        for pos in range(1, end - begin):
            previous = children[begin + pos - 1]
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    value = (
                        prefix[pos - 1, site, state]
                        * contributions[previous, site, state]
                    )
                    prefix[pos, site, state] = value
                    maximum = max(maximum, value)
                divisor = maximum if maximum > 0 else 1.0
                reciprocal = (
                    1.0 / divisor if divisor >= 2.2250738585072014e-308 else 0.0
                )
                for state in range(4):
                    prefix[pos, site, state] = (
                        prefix[pos, site, state] * reciprocal
                        if reciprocal
                        else prefix[pos, site, state] / divisor
                    )
        suffix[:] = 1.0
        for pos in range(end - begin - 1, -1, -1):
            child = children[begin + pos]
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    context[state] = (
                        outside[parent, site, state]
                        * prefix[pos, site, state]
                        * suffix[site, state]
                    )
                    maximum = max(maximum, context[state])
                divisor = maximum if maximum > 0 else 1.0
                reciprocal = (
                    1.0 / divisor if divisor >= 2.2250738585072014e-308 else 0.0
                )
                for state in range(4):
                    context[state] = (
                        context[state] * reciprocal
                        if reciprocal
                        else context[state] / divisor
                    )
                if counts[site] > 0 and not unknown[site]:
                    denominator, numerator = 0.0, 0.0
                    for state in range(4):
                        denominator += (
                            context[state] * contributions[child, site, state]
                        )
                        value = 0.0
                        for other in range(4):
                            value += (
                                partials[child, site, other]
                                * derivatives[child, state, other]
                            )
                        numerator += context[state] * value
                    scores[child] += counts[site] * numerator / denominator
                    if model_gradient:
                        weight = counts[site] / denominator
                        for state in range(4):
                            for other in range(4):
                                sensitivities[child, state, other] += context[state] * (
                                    partials[child, site, other] * weight
                                )
                if offsets[child] != offsets[child + 1]:
                    maximum = 0.0
                    for state in range(4):
                        value = 0.0
                        for other in range(4):
                            value += context[other] * transitions[child, other, state]
                        outside[child, site, state] = value
                        maximum = max(maximum, value)
                    divisor = maximum if maximum > 0 else 1.0
                    reciprocal = (
                        1.0 / divisor if divisor >= 2.2250738585072014e-308 else 0.0
                    )
                    for state in range(4):
                        outside[child, site, state] = (
                            outside[child, site, state] * reciprocal
                            if reciprocal
                            else outside[child, site, state] / divisor
                        )
                if pos:
                    maximum = 0.0
                    for state in range(4):
                        suffix[site, state] *= contributions[child, site, state]
                        maximum = max(maximum, suffix[site, state])
                    divisor = maximum if maximum > 0 else 1.0
                    reciprocal = (
                        1.0 / divisor if divisor >= 2.2250738585072014e-308 else 0.0
                    )
                    for state in range(4):
                        suffix[site, state] = (
                            suffix[site, state] * reciprocal
                            if reciprocal
                            else suffix[site, state] / divisor
                        )
    return scores, sensitivities
