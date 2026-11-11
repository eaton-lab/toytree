import numpy as np
from numba import njit
from toytree.infer.src.likelihood._sequence_pruning_numba import forward as original

@njit(cache=True, fastmath=False, error_model="numpy")
def implementation(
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
    scratch,
):
    """Use a proved positive bound, otherwise retain adaptive pruning.

    This path requires every transition entry and prior to be >= 1e-16,
    and at most three children per parent. After each child multiplication,
    the largest partial is >= 1e-32 (or normalized to one). A child's
    transition dot product is therefore >= 1e-48; a three-child product
    is >= 1e-144, safely normal. A root prior contributes at least 1e-16.
    This removes per-state fallback tests, not scaling or likelihood terms.
    Zero/tiny probabilities and higher-degree nodes use the original kernel.
    Validated observation vectors and stochastic transition matrices remain
    prerequisites shared with the original private kernel.
    """
    n, m, _ = partials.shape
    supported = np.min(pi) >= 1e-16
    for parent in range(ntips, n):
        supported = supported and offsets[parent+1] - offsets[parent] <= 3
    for edge in range(transitions.shape[0]):
        for state in range(4):
            for other in range(4):
                supported = supported and transitions[edge, state, other] >= 1e-16
    if not supported:
        return original(partials, logs, contributions, transitions, offsets,
                        children, ntips, pi, unknown, save_contributions)
    logs[:] = 0.0
    for tip in range(ntips):
        for state in range(4):
            for site in range(m):
                scratch[tip, state, site] = partials[tip, site, state]
    for parent in range(ntips, n):
        scratch[parent, :, :] = 1.0
        for pos in range(offsets[parent], offsets[parent + 1]):
            child = children[pos]
            for state in range(4):
                p0 = transitions[child, state, 0]
                p1 = transitions[child, state, 1]
                p2 = transitions[child, state, 2]
                p3 = transitions[child, state, 3]
                for site in range(m):
                    value = 0.0 + scratch[child, 0, site] * p0
                    value += scratch[child, 1, site] * p1
                    value += scratch[child, 2, site] * p2
                    value += scratch[child, 3, site] * p3
                    if save_contributions:
                        contributions[child, site, state] = value
                    scratch[parent, state, site] *= value
            for site in range(m):
                maximum = max(0.0, scratch[parent, 0, site], scratch[parent, 1, site], scratch[parent, 2, site], scratch[parent, 3, site])
                logs[parent, site] += logs[child, site]
                if maximum < 1e-32:
                    divisor = maximum if maximum > 0 else 1.0
                    for state in range(4):
                        scratch[parent, state, site] /= divisor
                    logs[parent, site] += np.log(maximum)
        for state in range(4):
            for site in range(m):
                partials[parent, site, state] = scratch[parent, state, site]
    rootprob = np.empty(m)
    site_logs = np.empty(m)
    for site in range(m):
        value = 0.0
        for state in range(4):
            value += partials[n - 1, site, state] * pi[state]
        rootprob[site] = value
        site_logs[site] = 0.0 if unknown[site] else logs[n - 1, site] + np.log(value)
    return rootprob, site_logs




def forward(partials, logs, contributions, transitions, offsets, children, ntips, pi, unknown, save_contributions):
    scratch = np.empty((partials.shape[0], 4, partials.shape[1]))
    return implementation(partials, logs, contributions, transitions, offsets, children, ntips, pi, unknown, save_contributions, scratch)
