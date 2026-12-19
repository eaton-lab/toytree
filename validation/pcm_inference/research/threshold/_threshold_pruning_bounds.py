"""Conservative observation bounds for private threshold-proposal screening.

An intersection of observations cannot be more probable than any one member.
Each liability has a known univariate Brownian marginal, even when all nodes
are correlated. The bounds below require neither independent observations nor
numerical integration of their joint distribution.
"""

from dataclasses import dataclass

import numpy as np

from validation.pcm_inference.research.threshold._threshold_adaptive import (
    _prior_variances,
)


@dataclass(frozen=True)
class ObservationBound:
    """Cache observed groups and Brownian marginal scales once per sampling run.

    Exactly zero edges already share a group in ThresholdTreeModel. Missing
    groups impose no constraint. Internal observations count like terminal ones.
    A fixed root has a point marginal; a free root uses its proper Normal prior.
    Only O(number of groups) storage and preparation are required.
    """

    groups: np.ndarray
    states: np.ndarray
    sd: np.ndarray
    mean: float
    roundoff: float

    @classmethod
    def from_model(cls, model):
        """Prepare the fixed marginal geometry without a dense covariance."""
        groups = np.flatnonzero(model.observed >= 0)
        return cls(
            groups,
            model.observed[groups].copy(),
            np.sqrt(_prior_variances(model)[groups]),
            model.priors["root_mean"] if model.root_fixed is None else model.root_fixed,
            64 * np.finfo(float).eps * (model.ngroups + 4),
        )


def observation_log_bound(cuts, geometry):
    """Return a log likelihood upper bound and the most restrictive group.

    For each observed interval use the smaller of two analytic bounds:
    interval width times its largest Normal density, and (when the interval
    lies on one side of the mean) half exp(-d**2/2), where d is the standardized
    distance to its nearest endpoint. For d >= 0 the latter follows by writing
    phi(z+d) = phi(z) exp(-d**2/2-d*z) and integrating z >= 0.

    These are conservative envelopes of the individual interval probabilities,
    not estimates of the joint likelihood. They avoid CDF subtraction and
    probability underflow. Widths are kept in liability units until taking logs.
    Floating-point margins loosen the bound; nonrepresentable calculations
    fall back to the bound of one. Only a contradictory point observation has
    exact log probability -inf. A minimum over groups is valid despite their
    phylogenetic correlation; multiplying the marginals would not be valid.
    """
    if not geometry.groups.size:
        return 0.0, None
    bounds = np.r_[-np.inf, cuts, np.inf]
    lower, upper = bounds[geometry.states], bounds[geometry.states + 1]
    point = geometry.sd == 0
    impossible = point & ~((lower <= geometry.mean) & (geometry.mean < upper))
    if impossible.any():
        return -np.inf, int(geometry.groups[np.flatnonzero(impossible)[0]])

    values = np.zeros(len(lower))
    active = ~point
    lo, hi, sd = lower[active], upper[active], geometry.sd[active]
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        # Move the distance toward zero to loosen rather than tighten the bound.
        distance = np.maximum(np.maximum(lo - geometry.mean, geometry.mean - hi), 0)
        distance = np.minimum(distance / sd, 1e150)
        distance *= max(0.0, 1.0 - geometry.roundoff)
        exponent = -0.5 * distance * distance
        on_one_side = (lo >= geometry.mean) | (hi <= geometry.mean)
        tail = np.where(on_one_side, exponent - np.log(2.0), 0.0)
        density = np.log(hi - lo) - np.log(sd) - 0.5 * np.log(2 * np.pi) + exponent
        bound = np.minimum(tail, density)
        # Include accumulated marginal-variance and elementary-operation rounding.
        bound += geometry.roundoff * (1 + np.abs(bound))
    values[active] = np.where(np.isfinite(bound), np.minimum(0.0, bound), 0.0)
    witness = int(np.argmin(values))
    return float(values[witness]), int(geometry.groups[witness])
