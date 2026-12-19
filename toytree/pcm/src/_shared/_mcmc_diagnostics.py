"""Rank-normalized MCMC diagnostics for arrays shaped (chains, draws).

The estimators follow Vehtari et al. (2021), DOI:10.1214/20-BA1221, with
split-chain, quantile and finite-sample conventions checked against the R
posterior package. Constants have undefined sampling diagnostics: a parameter
fixed by the model must be identified separately from an unmoving chain.
"""

import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata


def _split(values):
    """Split each chain in half, discarding the middle draw for odd lengths."""
    half = values.shape[1] // 2
    return np.concatenate((values[:, :half], values[:, -half:]), axis=0)


def _rank_normalize(values):
    """Transform pooled midranks with the Blom normal-score convention."""
    ranks = rankdata(values, method="average").reshape(values.shape)
    return ndtri((ranks - 0.375) / (values.size + 0.25))


def _constant(values):
    """Identify an exactly constant sample, independently of its physical units."""
    return np.all(values == values.flat[0])


def _standardize(values):
    """Remove scale before squared arithmetic to limit overflow/underflow."""
    scale = np.max(np.abs(values))
    scaled = values / scale if scale else values.copy()
    return scaled - scaled.mean()


def _rhat(values):
    """Compare within-chain and between-chain variances on transformed draws."""
    if _constant(values):
        return np.nan
    n = values.shape[1]
    within = np.var(values, axis=1, ddof=1).mean()
    between = np.var(values.mean(axis=1), ddof=1)
    if within == 0:
        return np.inf
    return float(np.sqrt((n - 1) / n + between / within))


def _ess(values):
    """Estimate ESS using initial positive, monotone autocorrelation pairs.

    FFT autocovariances use the biased denominator n. Negative correlation
    can yield ESS above the number of draws; the finite-sample cap is
    total_draws * log10(total_draws), matching posterior's convention.
    """
    m, n = values.shape
    if n < 3 or _constant(values):
        return np.nan
    values = _standardize(values)
    centered = values - values.mean(axis=1, keepdims=True)
    fft_length = 1 << (2 * n - 1).bit_length()
    transform = np.fft.rfft(centered, n=fft_length, axis=1)
    autocov = (
        np.fft.irfft(transform * transform.conj(), n=fft_length, axis=1)[:, :n].mean(
            axis=0
        )
        / n
    )
    within = autocov[0] * n / (n - 1)
    variance = autocov[0] + np.var(values.mean(axis=1), ddof=1)
    if variance <= 0 or not np.isfinite(variance):
        return np.nan
    correlations = 1 - (within - autocov) / variance
    correlations[0] = 1
    accepted = np.zeros(n)
    accepted[:2] = correlations[:2]
    end = 0
    pair = correlations[:2]
    while end < n - 5 and pair.sum() > 0:
        end += 2
        pair = correlations[end : end + 2]
        if pair.sum() >= 0:
            accepted[end : end + 2] = pair
    if pair[0] > 0:
        accepted[end] = pair[0]
    for start in range(2, end, 2):
        previous = accepted[start - 2 : start].sum()
        if accepted[start : start + 2].sum() > previous:
            accepted[start : start + 2] = previous / 2
    # For fewer than six iterations, posterior retains lag zero twice.
    pair_sum = accepted[:end].sum() if end else accepted[0]
    autocorrelation_time = -1 + 2 * pair_sum + accepted[end]
    return float(m * n / max(autocorrelation_time, 1 / np.log10(m * n)))


def chain_diagnostics(draws):
    """Return scalar diagnostics without treating constant chains as converged.

    Parameters
    ----------
    draws : array-like, shape (nchains, ndraws)
        Ordered post-warmup draws of one scalar parameter. At least two chains
        and six draws per chain are required. Nonfinite draws produce undefined
        diagnostics, preserving evidence of incomplete or failed chains.

    Returns
    -------
    dict
        ``rhat`` is the maximum of rank-normalized split and folded-split
        estimates. ``ess_bulk`` uses normal scores; ``ess_tail`` is the minimum
        ESS of indicators at the pooled 5th and 95th percentiles. ``ess_mean``
        uses untransformed split draws. ``mcse_mean`` divides the pooled sample
        SD by the square root of that raw ESS, not the rank ESS. Estimates are
        undefined for constant draws. These are sampling checks, not a proof
        of convergence or a test that the evolutionary model fits the data.
    """
    values = np.asarray(draws, dtype=float)
    if values.ndim != 2 or values.shape[0] < 2 or values.shape[1] < 6:
        raise ValueError("Diagnostics require at least two chains and six draws.")
    result = dict.fromkeys(
        ("rhat", "ess_bulk", "ess_tail", "ess_mean", "mcse_mean"), np.nan
    )
    if not np.isfinite(values).all() or _constant(values):
        return result
    split = _split(values)
    scores = _rank_normalize(split)
    # Folding uses the pooled median before the odd-length middle draw is removed.
    with np.errstate(over="ignore"):
        folded = np.abs(values - np.median(values))
    if not np.isfinite(folded).all():
        scaled = _standardize(values)
        folded = np.abs(scaled - np.median(scaled))
    folded_scores = _rank_normalize(_split(folded))
    result["rhat"] = float(np.maximum(_rhat(scores), _rhat(folded_scores)))
    result["ess_bulk"] = _ess(scores)
    result["ess_tail"] = float(
        np.minimum.reduce(
            [
                _ess(_split((values <= q).astype(float)))
                for q in np.quantile(values, [0.05, 0.95])
            ]
        )
    )
    result["ess_mean"] = _ess(split)
    scale = np.max(np.abs(values))
    result["mcse_mean"] = float(
        np.std(values / scale, ddof=1) / np.sqrt(result["ess_mean"]) * scale
    )
    return result


def diagnostic_chunk_size(nchains, ndraws):
    """Budget approximately 64 MiB of live work arrays, with at least one column."""
    return max(1, min(128, 64 * 1024**2 // max(1, nchains * ndraws * 256)))


def _batch_rhat(values):
    """Vectorized scalar R-hat convention for (quantities, chains, draws)."""
    n = values.shape[-1]
    within = values.var(axis=2, ddof=1).mean(axis=1)
    between = values.mean(axis=2).var(axis=1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        result = np.sqrt((n - 1) / n + between / within)
    result[within == 0] = np.inf
    result[np.all(values == values[:, :1, :1], axis=(1, 2))] = np.nan
    return result


def _batch_ess(values):
    """Batch FFTs while preserving each quantity's Geyer stopping position."""
    q, m, n = values.shape
    scale = np.max(np.abs(values), axis=(1, 2), keepdims=True)
    scaled = values / np.where(scale == 0, 1, scale)
    scaled -= scaled.mean(axis=(1, 2), keepdims=True)
    centered = scaled - scaled.mean(axis=2, keepdims=True)
    length = 1 << (2 * n - 1).bit_length()
    transform = np.fft.rfft(centered, n=length, axis=2)
    autocov = (
        np.fft.irfft(transform * transform.conj(), n=length, axis=2)[:, :, :n].mean(
            axis=1
        )
        / n
    )
    within = autocov[:, 0] * n / (n - 1)
    variance = autocov[:, 0] + scaled.mean(axis=2).var(axis=1, ddof=1)
    valid = (variance > 0) & np.isfinite(variance)
    with np.errstate(divide="ignore", invalid="ignore"):
        correlations = 1 - (within[:, None] - autocov) / variance[:, None]
    correlations[:, 0] = 1
    accepted = np.zeros((q, n))
    accepted[:, :2] = correlations[:, :2]
    ends = np.zeros(q, dtype=int)
    pairs = correlations[:, :2].copy()
    while True:
        indices = np.flatnonzero(valid & (ends < n - 5) & (pairs.sum(axis=1) > 0))
        if not len(indices):
            break
        ends[indices] += 2
        pairs[indices] = correlations[
            indices[:, None], ends[indices, None] + np.arange(2)
        ]
        positive = indices[pairs[indices].sum(axis=1) >= 0]
        accepted[positive[:, None], ends[positive, None] + np.arange(2)] = pairs[
            positive
        ]
    indices = np.flatnonzero(pairs[:, 0] > 0)
    accepted[indices, ends[indices]] = pairs[indices, 0]
    for start in range(2, int(ends.max()), 2):
        previous = accepted[:, start - 2 : start].sum(axis=1)
        indices = np.flatnonzero(
            (ends > start) & (accepted[:, start : start + 2].sum(axis=1) > previous)
        )
        accepted[indices, start : start + 2] = previous[indices, None] / 2
    pair_sum = np.sum(np.where(np.arange(n) < ends[:, None], accepted, 0), axis=1)
    pair_sum[ends == 0] = accepted[ends == 0, 0]
    tau = -1 + 2 * pair_sum + accepted[np.arange(q), ends]
    result = m * n / np.maximum(tau, 1 / np.log10(m * n))
    result[~valid] = np.nan
    return result


def chain_diagnostics_batch(draws):
    """Return scalar-equivalent diagnostics for a bounded (chains, draws, q) block.

    Callers choose blocks with ``diagnostic_chunk_size``. No chain is pooled
    before diagnostics; ranking pools draws separately within each quantity.
    """
    raw = np.asarray(draws, dtype=float)
    if raw.ndim != 3 or raw.shape[0] < 2 or raw.shape[1] < 6:
        raise ValueError("Diagnostics require two chains and six draws per quantity.")
    values = np.ascontiguousarray(np.moveaxis(raw, 2, 0))
    result = {
        key: np.full(len(values), np.nan)
        for key in ("rhat", "ess_bulk", "ess_tail", "ess_mean", "mcse_mean")
    }
    valid = np.isfinite(values).all(axis=(1, 2)) & ~np.all(
        values == values[:, :1, :1], axis=(1, 2)
    )
    if not valid.any():
        return result
    values = values[valid]
    half = values.shape[2] // 2

    def split(x):
        return np.concatenate((x[:, :, :half], x[:, :, -half:]), axis=1)

    def rank(x):
        ranks = rankdata(x.reshape(len(x), -1), axis=1, method="average")
        return ndtri((ranks - 0.375) / (ranks.shape[1] + 0.25)).reshape(x.shape)

    split_values = split(values)
    scores = rank(split_values)
    with np.errstate(over="ignore"):
        folded = np.abs(values - np.median(values, axis=(1, 2))[:, None, None])
    overflow = ~np.isfinite(folded).all(axis=(1, 2))
    if overflow.any():
        scaled = (
            values[overflow]
            / np.max(np.abs(values[overflow]), axis=(1, 2))[:, None, None]
        )
        scaled -= scaled.mean(axis=(1, 2), keepdims=True)
        folded[overflow] = np.abs(
            scaled - np.median(scaled, axis=(1, 2))[:, None, None]
        )
    result["rhat"][valid] = np.maximum(
        _batch_rhat(scores), _batch_rhat(rank(split(folded)))
    )
    result["ess_bulk"][valid] = _batch_ess(scores)
    quantiles = np.quantile(values, [0.05, 0.95], axis=(1, 2))
    tails = [
        _batch_ess(split((values <= cut[:, None, None]).astype(float)))
        for cut in quantiles
    ]
    result["ess_tail"][valid] = np.minimum(*tails)
    ess = _batch_ess(split_values)
    result["ess_mean"][valid] = ess
    scale = np.max(np.abs(values), axis=(1, 2))
    result["mcse_mean"][valid] = (
        np.std(values / scale[:, None, None], axis=(1, 2), ddof=1)
        / np.sqrt(ess)
        * scale
    )
    return result
