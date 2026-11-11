"""Serial checked spectral transitions for optional compiled likelihood paths."""

import numpy as np
from numba import njit


@njit(cache=True, fastmath=False, error_model="numpy")
def checked_transitions(lengths, rates, eigenvalues, vectors, pi):
    """Return transitions and a status, retaining reference validation bounds."""
    matrices = np.empty((len(lengths), len(rates), 4, 4))
    decay = np.empty(4)
    for edge in range(len(lengths)):
        for cat in range(len(rates)):
            distance = lengths[edge] * rates[cat]
            if not np.isfinite(distance) or distance < 0:
                return matrices, 1
            # Near identity, avoid subtracting O(1) spectral contributions
            # to recover tiny off-diagonal probabilities.
            short = distance * abs(eigenvalues[0]) <= 0.1
            for k in range(4):
                argument = distance * eigenvalues[k]
                decay[k] = np.expm1(argument) if short else np.exp(argument)
            for i in range(4):
                total = 0.0
                for j in range(4):
                    value = 0.0
                    for k in range(4):
                        value += (vectors[i, k] * decay[k]) * vectors[j, k]
                    value *= np.sqrt(pi[j] / pi[i])
                    if short and i == j:
                        value += 1.0
                    if distance == 0:
                        value = 1.0 if i == j else 0.0
                    if not np.isfinite(value) or value < -1e-10:
                        return matrices, 2
                    matrices[edge, cat, i, j] = value
                    total += value
                # np.allclose(row_sum, 1, atol=1e-10), default rtol=1e-5.
                if not np.isfinite(total) or abs(total - 1.0) > 1e-10 + 1e-5:
                    return matrices, 2
                total = 0.0
                for j in range(4):
                    matrices[edge, cat, i, j] = max(0.0, matrices[edge, cat, i, j])
                    total += matrices[edge, cat, i, j]
                for j in range(4):
                    matrices[edge, cat, i, j] /= total
    return matrices, 0
