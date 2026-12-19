"""Optional node-major pruning kernels with reusable, explicitly owned buffers."""

import numpy as np
from numba import njit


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
    """Update every internal partial and log scale; traverse contiguous patterns."""
    n, m, _ = partials.shape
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
    return (rootprob, site_logs)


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
    context = np.empty(4)
    for site in range(m):
        outside[n - 1, site] = pi
    for parent in range(n - 1, -1, -1):
        begin, end = (offsets[parent], offsets[parent + 1])
        if begin == end:
            continue
        prefix[0, :, :] = 1.0
        for pos in range(1, end - begin):
            previous = children[begin + pos - 1]
            for site in range(m):
                maximum = 0.0
                value = prefix[pos - 1, site, 0] * contributions[previous, site, 0]
                prefix[pos, site, 0] = value
                maximum = max(maximum, value)
                value = prefix[pos - 1, site, 1] * contributions[previous, site, 1]
                prefix[pos, site, 1] = value
                maximum = max(maximum, value)
                value = prefix[pos - 1, site, 2] * contributions[previous, site, 2]
                prefix[pos, site, 2] = value
                maximum = max(maximum, value)
                value = prefix[pos - 1, site, 3] * contributions[previous, site, 3]
                prefix[pos, site, 3] = value
                maximum = max(maximum, value)
                divisor = maximum if maximum > 0 else 1.0
                prefix[pos, site, 0] /= divisor
                prefix[pos, site, 1] /= divisor
                prefix[pos, site, 2] /= divisor
                prefix[pos, site, 3] /= divisor
        suffix[:] = 1.0
        for pos in range(end - begin - 1, -1, -1):
            child = children[begin + pos]
            for site in range(m):
                maximum = 0.0
                context[0] = (
                    outside[parent, site, 0] * prefix[pos, site, 0] * suffix[site, 0]
                )
                maximum = max(maximum, context[0])
                context[1] = (
                    outside[parent, site, 1] * prefix[pos, site, 1] * suffix[site, 1]
                )
                maximum = max(maximum, context[1])
                context[2] = (
                    outside[parent, site, 2] * prefix[pos, site, 2] * suffix[site, 2]
                )
                maximum = max(maximum, context[2])
                context[3] = (
                    outside[parent, site, 3] * prefix[pos, site, 3] * suffix[site, 3]
                )
                maximum = max(maximum, context[3])
                divisor = maximum if maximum > 0 else 1.0
                context[0] /= divisor
                context[1] /= divisor
                context[2] /= divisor
                context[3] /= divisor
                if counts[site] > 0 and (not unknown[site]):
                    denominator, numerator = (0.0, 0.0)
                    denominator += context[0] * contributions[child, site, 0]
                    value = 0.0
                    value += partials[child, site, 0] * derivatives[child, 0, 0]
                    value += partials[child, site, 1] * derivatives[child, 0, 1]
                    value += partials[child, site, 2] * derivatives[child, 0, 2]
                    value += partials[child, site, 3] * derivatives[child, 0, 3]
                    numerator += context[0] * value
                    denominator += context[1] * contributions[child, site, 1]
                    value = 0.0
                    value += partials[child, site, 0] * derivatives[child, 1, 0]
                    value += partials[child, site, 1] * derivatives[child, 1, 1]
                    value += partials[child, site, 2] * derivatives[child, 1, 2]
                    value += partials[child, site, 3] * derivatives[child, 1, 3]
                    numerator += context[1] * value
                    denominator += context[2] * contributions[child, site, 2]
                    value = 0.0
                    value += partials[child, site, 0] * derivatives[child, 2, 0]
                    value += partials[child, site, 1] * derivatives[child, 2, 1]
                    value += partials[child, site, 2] * derivatives[child, 2, 2]
                    value += partials[child, site, 3] * derivatives[child, 2, 3]
                    numerator += context[2] * value
                    denominator += context[3] * contributions[child, site, 3]
                    value = 0.0
                    value += partials[child, site, 0] * derivatives[child, 3, 0]
                    value += partials[child, site, 1] * derivatives[child, 3, 1]
                    value += partials[child, site, 2] * derivatives[child, 3, 2]
                    value += partials[child, site, 3] * derivatives[child, 3, 3]
                    numerator += context[3] * value
                    scores[child] += counts[site] * numerator / denominator
                    if model_gradient:
                        weight = counts[site] / denominator
                        sensitivities[child, 0, 0] += context[0] * (
                            partials[child, site, 0] * weight
                        )
                        sensitivities[child, 0, 1] += context[0] * (
                            partials[child, site, 1] * weight
                        )
                        sensitivities[child, 0, 2] += context[0] * (
                            partials[child, site, 2] * weight
                        )
                        sensitivities[child, 0, 3] += context[0] * (
                            partials[child, site, 3] * weight
                        )
                        sensitivities[child, 1, 0] += context[1] * (
                            partials[child, site, 0] * weight
                        )
                        sensitivities[child, 1, 1] += context[1] * (
                            partials[child, site, 1] * weight
                        )
                        sensitivities[child, 1, 2] += context[1] * (
                            partials[child, site, 2] * weight
                        )
                        sensitivities[child, 1, 3] += context[1] * (
                            partials[child, site, 3] * weight
                        )
                        sensitivities[child, 2, 0] += context[2] * (
                            partials[child, site, 0] * weight
                        )
                        sensitivities[child, 2, 1] += context[2] * (
                            partials[child, site, 1] * weight
                        )
                        sensitivities[child, 2, 2] += context[2] * (
                            partials[child, site, 2] * weight
                        )
                        sensitivities[child, 2, 3] += context[2] * (
                            partials[child, site, 3] * weight
                        )
                        sensitivities[child, 3, 0] += context[3] * (
                            partials[child, site, 0] * weight
                        )
                        sensitivities[child, 3, 1] += context[3] * (
                            partials[child, site, 1] * weight
                        )
                        sensitivities[child, 3, 2] += context[3] * (
                            partials[child, site, 2] * weight
                        )
                        sensitivities[child, 3, 3] += context[3] * (
                            partials[child, site, 3] * weight
                        )
                if offsets[child] != offsets[child + 1]:
                    maximum = 0.0
                    value = 0.0
                    value += context[0] * transitions[child, 0, 0]
                    value += context[1] * transitions[child, 1, 0]
                    value += context[2] * transitions[child, 2, 0]
                    value += context[3] * transitions[child, 3, 0]
                    outside[child, site, 0] = value
                    maximum = max(maximum, value)
                    value = 0.0
                    value += context[0] * transitions[child, 0, 1]
                    value += context[1] * transitions[child, 1, 1]
                    value += context[2] * transitions[child, 2, 1]
                    value += context[3] * transitions[child, 3, 1]
                    outside[child, site, 1] = value
                    maximum = max(maximum, value)
                    value = 0.0
                    value += context[0] * transitions[child, 0, 2]
                    value += context[1] * transitions[child, 1, 2]
                    value += context[2] * transitions[child, 2, 2]
                    value += context[3] * transitions[child, 3, 2]
                    outside[child, site, 2] = value
                    maximum = max(maximum, value)
                    value = 0.0
                    value += context[0] * transitions[child, 0, 3]
                    value += context[1] * transitions[child, 1, 3]
                    value += context[2] * transitions[child, 2, 3]
                    value += context[3] * transitions[child, 3, 3]
                    outside[child, site, 3] = value
                    maximum = max(maximum, value)
                    divisor = maximum if maximum > 0 else 1.0
                    outside[child, site, 0] /= divisor
                    outside[child, site, 1] /= divisor
                    outside[child, site, 2] /= divisor
                    outside[child, site, 3] /= divisor
                if pos:
                    maximum = 0.0
                    suffix[site, 0] *= contributions[child, site, 0]
                    maximum = max(maximum, suffix[site, 0])
                    suffix[site, 1] *= contributions[child, site, 1]
                    maximum = max(maximum, suffix[site, 1])
                    suffix[site, 2] *= contributions[child, site, 2]
                    maximum = max(maximum, suffix[site, 2])
                    suffix[site, 3] *= contributions[child, site, 3]
                    maximum = max(maximum, suffix[site, 3])
                    divisor = maximum if maximum > 0 else 1.0
                    suffix[site, 0] /= divisor
                    suffix[site, 1] /= divisor
                    suffix[site, 2] /= divisor
                    suffix[site, 3] /= divisor
    return (scores, sensitivities)
