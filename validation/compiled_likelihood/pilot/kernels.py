"""Optional, serial validation prototypes. Never imported by public ToyTree code."""
import numpy as np
from numba import njit


@njit(cache=True, fastmath=False, error_model="numpy")
def normalize(x):
    scale = max(max(x[0], x[1]), max(x[2], x[3]))
    if scale > 0:
        x /= scale
    return scale


@njit(cache=True, fastmath=False, error_model="numpy")
def prune(leaves, offsets, children, transitions, derivatives, pi, counts, unknown,
          gradient):
    """Reuse O(nodes) scratch across patterns, retaining child product scaling."""
    n = len(offsets) - 1
    m = len(counts)
    partial = np.empty((n, 4))
    contributions = np.empty((n, 4))
    outside = np.empty((n, 4))
    prefix = np.empty((n, 4))
    logscale = np.empty(n)
    site = np.empty(m)
    scores = np.zeros(n)
    for s in range(m):
        logscale[:] = 0
        partial[:len(leaves)] = leaves[:, s, :]
        for parent in range(n):
            if offsets[parent] == offsets[parent + 1]:
                continue
            partial[parent, :] = 1
            for pos in range(offsets[parent], offsets[parent + 1]):
                child = children[pos]
                for i in range(4):
                    val = 0.
                    for j in range(4):
                        val += partial[child, j] * transitions[child, i, j]
                    contributions[child, i] = val
                    partial[parent, i] *= val
                scale = normalize(partial[parent])
                logscale[parent] += logscale[child] + np.log(scale)
        probability = 0.
        for i in range(4):
            probability += partial[n-1, i] * pi[i]
        site[s] = 0. if unknown[s] else logscale[n-1] + np.log(probability)
        if not gradient or unknown[s] or counts[s] == 0:
            continue
        outside[n-1] = pi
        for parent in range(n-1, -1, -1):
            begin, end = offsets[parent], offsets[parent+1]
            if begin == end:
                continue
            prefix[begin, :] = 1
            for pos in range(begin+1, end):
                prefix[pos] = prefix[pos-1] * contributions[children[pos-1]]
                normalize(prefix[pos])
            suffix = np.ones(4)
            for pos in range(end-1, begin-1, -1):
                child = children[pos]
                context = outside[parent] * prefix[pos] * suffix
                normalize(context)
                denominator, numerator = 0., 0.
                for i in range(4):
                    denominator += context[i] * contributions[child, i]
                    deriv = 0.
                    for j in range(4):
                        deriv += partial[child, j] * derivatives[child, i, j]
                    numerator += context[i] * deriv
                scores[child] += counts[s] * numerator / denominator
                if offsets[child] != offsets[child+1]:
                    for j in range(4):
                        val = 0.
                        for i in range(4):
                            val += context[i] * transitions[child, i, j]
                        outside[child, j] = val
                    normalize(outside[child])
                if pos > begin:
                    suffix *= contributions[child]
                    normalize(suffix)
    return site, scores


@njit(cache=True, fastmath=False, error_model="numpy")
def local(sides, matrices, derivatives, pi, order, logs, gradient):
    """Five-edge category likelihoods and derivatives; marginalization stays NumPy."""
    k, m = logs.shape
    category_logs = np.empty_like(logs)
    scores = np.zeros((k, m, 5))
    a, b, c, d = order
    contributions = np.empty((4, 4))
    for cat in range(k):
        for s in range(m):
            for edge in range(4):
                for i in range(4):
                    val = 0.
                    for j in range(4):
                        val += sides[edge, cat, s, j] * matrices[edge, cat, i, j]
                    contributions[edge, i] = val
            left = contributions[a] * contributions[b]
            right = contributions[c] * contributions[d]
            ls, rs = normalize(left), normalize(right)
            propagated = np.zeros(4)
            for i in range(4):
                for j in range(4):
                    propagated[i] += right[j] * matrices[4, cat, i, j]
            probability = 0.
            for i in range(4):
                probability += left[i] * propagated[i] * pi[i]
            category_logs[cat, s] = logs[cat, s] + np.log(ls) + np.log(rs) + np.log(probability)
            if not gradient or probability <= 0:
                continue
            for pos in range(4):
                edge = order[pos]
                other = order[pos ^ 1]
                product = np.empty(4)
                for i in range(4):
                    val = 0.
                    for j in range(4):
                        val += sides[edge, cat, s, j] * derivatives[edge, cat, i, j]
                    product[i] = val * contributions[other, i]
                numerator = 0.
                if pos < 2:
                    for i in range(4):
                        numerator += product[i] / (ls if ls > 0 else 1.) * propagated[i] * pi[i]
                else:
                    for i in range(4):
                        val = 0.
                        for j in range(4):
                            val += product[j] / (rs if rs > 0 else 1.) * matrices[4, cat, i, j]
                        numerator += left[i] * val * pi[i]
                scores[cat, s, edge] = numerator / probability
            numerator = 0.
            for i in range(4):
                val = 0.
                for j in range(4):
                    val += right[j] * derivatives[4, cat, i, j]
                numerator += left[i] * val * pi[i]
            scores[cat, s, 4] = numerator / probability
    return category_logs, scores
