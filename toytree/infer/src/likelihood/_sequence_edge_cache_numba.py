"""Compiled fixed-edge flank construction with bounded traversal scratch."""

import numpy as np
from numba import njit


@njit(cache=True, fastmath=False, error_model="numpy")
def factors(partials, logs, transitions, offsets, children, pi):
    n, m, _ = partials.shape
    degree = 1
    for i in range(n):
        degree = max(degree, offsets[i + 1] - offsets[i])
    left = np.empty((n - 1, m, 4))
    scales = np.empty((n - 1, m))
    incoming = np.empty((m, 4))
    incoming_log = np.empty(m)
    prefix = np.empty((degree, m, 4))
    prefix_log = np.empty((degree, m))
    contribution = np.empty((degree, m, 4))
    suffix = np.empty((m, 4))
    suffix_log = np.empty(m)
    for parent in range(n - 1, -1, -1):
        begin, end = offsets[parent], offsets[parent + 1]
        if begin == end:
            continue
        if parent == n - 1:
            for site in range(m):
                incoming[site] = pi
                incoming_log[site] = 0.0
        else:
            np.dot(left[parent], transitions[parent], incoming)
            incoming_log[:] = scales[parent]
        for pos in range(end - begin):
            child = children[begin + pos]
            np.dot(partials[child], transitions[child].T, contribution[pos])
        prefix[0] = incoming
        prefix_log[0] = incoming_log
        for pos in range(1, end - begin):
            child = children[begin + pos - 1]
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    value = (
                        prefix[pos - 1, site, state]
                        * contribution[pos - 1, site, state]
                    )
                    prefix[pos, site, state] = value
                    maximum = max(maximum, value)
                divisor = maximum if maximum > 0 else 1.0
                for state in range(4):
                    prefix[pos, site, state] /= divisor
                prefix_log[pos, site] = (
                    prefix_log[pos - 1, site] + logs[child, site] + np.log(maximum)
                )
        suffix[:] = 1.0
        suffix_log[:] = 0.0
        for pos in range(end - begin - 1, -1, -1):
            child = children[begin + pos]
            for site in range(m):
                maximum = 0.0
                for state in range(4):
                    value = prefix[pos, site, state] * suffix[site, state]
                    left[child, site, state] = value
                    maximum = max(maximum, value)
                divisor = maximum if maximum > 0 else 1.0
                for state in range(4):
                    left[child, site, state] /= divisor
                scales[child, site] = (
                    prefix_log[pos, site] + suffix_log[site] + np.log(maximum)
                )
                if pos:
                    maximum = 0.0
                    for state in range(4):
                        suffix[site, state] *= contribution[pos, site, state]
                        maximum = max(maximum, suffix[site, state])
                    divisor = maximum if maximum > 0 else 1.0
                    for state in range(4):
                        suffix[site, state] /= divisor
                    suffix_log[site] = (
                        suffix_log[site] + logs[child, site] + np.log(maximum)
                    )
    scales += logs[:-1]
    return left, scales
