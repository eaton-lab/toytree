"""Optional serial NNI kernel; imported only by explicit backend selection."""

import numpy as np
from numba import njit


@njit(cache=True, fastmath=False, error_model="numpy", inline="always")
def normalize(x):
    """Normalize four states in place without relaxed floating-point rules."""
    scale = max(max(x[0], x[1]), max(x[2], x[3]))
    if scale > 0:
        x[0] /= scale
        x[1] /= scale
        x[2] /= scale
        x[3] /= scale
    return scale


@njit(cache=True, fastmath=False, error_model="numpy")
def local(sides, matrices, derivatives, pi, order, logs, gradient):
    """Five-edge category likelihoods and derivatives; marginalization stays NumPy."""
    k, m = logs.shape
    category_logs = np.empty_like(logs)
    scores = np.zeros((k, m, 5))
    a, b, c, d = order
    contributions = np.empty((4, 4))
    left, right = np.empty(4), np.empty(4)
    product, propagated = np.empty(4), np.empty(4)
    for cat in range(k):
        for s in range(m):
            for edge in range(4):
                for i in range(4):
                    val = 0.0
                    for j in range(4):
                        val += sides[edge][cat, s, j] * matrices[edge, cat, i, j]
                    contributions[edge, i] = val
            for state in range(4):
                left[state] = contributions[a, state] * contributions[b, state]
                right[state] = contributions[c, state] * contributions[d, state]
            ls, rs = normalize(left), normalize(right)
            propagated[:] = 0.0
            for i in range(4):
                for j in range(4):
                    propagated[i] += right[j] * matrices[4, cat, i, j]
            probability = 0.0
            for i in range(4):
                probability += left[i] * propagated[i] * pi[i]
            category_logs[cat, s] = (
                logs[cat, s] + np.log(ls) + np.log(rs) + np.log(probability)
            )
            if not gradient or probability <= 0:
                continue
            for pos in range(4):
                edge = order[pos]
                other = order[pos ^ 1]
                for i in range(4):
                    val = 0.0
                    for j in range(4):
                        val += sides[edge][cat, s, j] * derivatives[edge, cat, i, j]
                    product[i] = val * contributions[other, i]
                numerator = 0.0
                if pos < 2:
                    for i in range(4):
                        numerator += (
                            product[i] / (ls if ls > 0 else 1.0) * propagated[i] * pi[i]
                        )
                else:
                    for i in range(4):
                        val = 0.0
                        for j in range(4):
                            val += (
                                product[j]
                                / (rs if rs > 0 else 1.0)
                                * matrices[4, cat, i, j]
                            )
                        numerator += left[i] * val * pi[i]
                scores[cat, s, edge] = numerator / probability
            numerator = 0.0
            for i in range(4):
                val = 0.0
                for j in range(4):
                    val += right[j] * derivatives[4, cat, i, j]
                numerator += left[i] * val * pi[i]
            scores[cat, s, 4] = numerator / probability
    return category_logs, scores
