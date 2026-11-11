"""Prototype: direct binary sibling products with a fragile-value fallback."""
import numpy as np
from numba import njit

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
        binary = end - begin == 2
        if not binary:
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
                sibling_max = 0.0
                fragile = False
                sibling = children[begin + 1 - pos] if binary else child
                if binary:
                    for state in range(4):
                        c = contributions[sibling, site, state]
                        o = outside[parent, site, state]
                        sibling_max = max(sibling_max, c)
                        fragile = fragile or (0 < c < 1e-64) or (0 < o < 1e-64)
                sibling_divisor = sibling_max if sibling_max > 0 else 1.0
                sibling_reciprocal = (
                    1.0 / sibling_divisor
                    if fragile and sibling_divisor >= 2.2250738585072014e-308
                    else 0.0
                )
                for state in range(4):
                    if binary:
                        c = contributions[sibling, site, state]
                        if fragile:
                            c = c * sibling_reciprocal if sibling_reciprocal else c / sibling_divisor
                        context[state] = outside[parent, site, state] * c
                    else:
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
                if pos and not binary:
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
