"""Optional node-major pruning kernels with reusable, explicitly owned buffers."""

import numpy as np
from numba import njit

from validation.inference_cleanup.import_snapshot import load_snapshot
full_scale = load_snapshot('validation.adaptive_pruning_scale.reference').forward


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
    for value in pi:
        if 0 < value < 1e-64:
            return full_scale(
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
                    return full_scale(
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
                        return full_scale(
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
