"""Sampling checks for a posterior probability mean, including discrete draws.

Tail ESS describes estimation of quantiles of the estimator sequence. It can be
undefined when a quantile falls on a large atom, even though the sequence has a
well-estimated mean. Keep it in the output, but do not use it as a mean-precision
gate. Parameter/credible-interval diagnostics retain their existing tail checks.
"""

import numpy as np

from toytree.pcm.src._mcmc_diagnostics import _rank_normalize, _rhat, _split


def probability_status(record, draws):
    """Classify a nonfixed probability estimator; update a degenerate folded R-hat.

    A finite rank/folded split R-hat <= 1.01, bulk and mean ESS >= 400, and
    finite MCSE are required. Every chain must move. Binary estimators also
    require at least 20 effective occurrences of each outcome, a conservative
    rare-event guard rather than a guarantee of normal-approximation coverage.
    Analytically fixed expectations are handled separately by the caller.
    """
    values = np.asarray(draws)
    if not np.isfinite(values).all():
        return "check_mixing"
    if np.all(values == values.flat[0]):
        return "unvisited_or_unmoving"
    if np.any(np.all(values == values[:, :1], axis=1)):
        return "check_mixing"

    # For exactly balanced binary draws, folding about 0.5 makes every value
    # identical. The ordinary rank R-hat still checks between-chain agreement;
    # the folded statistic contains no additional information in this case.
    if np.isnan(record["rhat"]):
        folded = np.abs(values - np.median(values))
        if np.all(folded == folded.flat[0]):
            record["rhat"] = _rhat(_rank_normalize(_split(values)))

    required = ("rhat", "ess_bulk", "ess_mean", "mcse_mean")
    if not all(np.isfinite(record[key]) for key in required):
        return "check_mixing"
    if (
        record["rhat"] > 1.01
        or record["ess_bulk"] < 400
        or record["ess_mean"] < 400
    ):
        return "check_mixing"
    if np.all((values == 0) | (values == 1)):
        # Cap at the actual count even for negatively correlated chains whose
        # estimated ESS exceeds their length. Smooth conditional expectations
        # are not event counts and must not be subject to this Bernoulli guard.
        effective = min(values.size, record["ess_mean"])
        if effective * min(record["mean"], 1 - record["mean"]) < 20:
            return "insufficient_events"
    return "passed"
