"""Independent likelihood targets for changing Brownian threshold cutpoints.

These calculations use scalar Gaussian conditioning and adaptive integration.
They do not import the production tree model, simulation, pruning, or Gaussian
interval helper. Narrow-interval width is calculated before standardization.
"""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import log_ndtr


def log_interval(lower, upper, mean, sd):
    """Independent log Gaussian mass, preserving tiny original interval widths.

    A centered density Taylor expansion handles narrow intervals. Its retained
    terms are through width**4, with expansion restricted to width*(1+|z|)<.001.
    Elsewhere, reflected log CDF differences avoid upper-tail cancellation.
    Inputs are scalar endpoints and positive SD, with array-valued means allowed.
    """
    mean = np.asarray(mean, float)
    a, b = (lower - mean) / sd, (upper - mean) / sd
    if lower >= upper:
        return np.full_like(mean, -np.inf)
    reflect = a > 0
    left, right = np.where(reflect, -b, a), np.where(reflect, -a, b)
    with np.errstate(invalid="ignore", divide="ignore"):
        high, low = log_ndtr(right), log_ndtr(left)
        answer = high + np.log(-np.expm1(low - high))
    if np.isfinite(lower) and np.isfinite(upper):
        width = (upper - lower) / sd
        z = (lower + (upper - lower) / 2 - mean) / sd
        small = width * (1 + np.abs(z)) < 1e-3
        # Normal-density derivatives give the even centered integral terms.
        if np.any(small):
            narrow_z = z[small]
            correction = (narrow_z * narrow_z - 1) * width**2 / 24
            correction += (narrow_z**4 - 6 * narrow_z * narrow_z + 3) * width**4 / 1920
            expansion = (
                np.log(width) - 0.5 * np.log(2 * np.pi) - 0.5 * narrow_z * narrow_z
            )
            expansion += np.log1p(correction)
            answer = np.array(answer, copy=True)
            answer[small] = expansion
    return answer


def star_target(times, states, cuts, *, mean=0.0, sd=1.0, root_state=-1):
    """Integrate a star likelihood over a proper root prior, or fix its root.

    The first cut need not be zero for this independent reference. Missing
    states (-1) contribute one; zero branches impose exact root intervals.
    The mode search is bounded to 40 prior SDs, but integrals include the full
    infinite tails. An out-of-range mode raises instead of producing a target.
    """
    bounds = np.r_[-np.inf, cuts, np.inf]
    lower, upper = (
        bounds[root_state : root_state + 2] if root_state >= 0 else (-np.inf, np.inf)
    )
    observations = []
    for duration, state in zip(times, states):
        if state < 0:
            continue
        a, b = bounds[state : state + 2]
        if duration == 0:
            lower, upper = max(lower, a), min(upper, b)
        else:
            observations.append((a, b, np.sqrt(duration)))
    if lower >= upper:
        return dict(log_likelihood=-np.inf, relative_error=0.0)

    def log_likelihood(root):
        return sum(
            float(log_interval(a, b, root, scale)) for a, b, scale in observations
        )

    if sd == 0:
        mass = log_likelihood(mean) if lower <= mean < upper else -np.inf
        return dict(log_likelihood=mass, relative_error=0.0)
    # An observed zero-edge tip can restrict the root to a tiny interval.
    # Map that interval to [0, 1] before subtracting its nonzero prior mean;
    # independently standardized endpoints can otherwise lose its width.
    if np.isfinite(lower) and np.isfinite(upper):
        width = upper - lower
        middle = lower + width / 2
        zmid = (middle - mean) / sd
        if width / sd * (1 + abs(zmid)) < 1e-3:

            def on_unit_interval(u):
                root = lower + width * u
                z = (root - mean) / sd
                return -0.5 * z * z - 0.5 * np.log(2 * np.pi) + log_likelihood(root)

            peak = on_unit_interval(0.5)
            mass, error = quad(
                lambda u: np.exp(on_unit_interval(u) - peak),
                0.0,
                1.0,
                epsabs=1e-11,
                epsrel=1e-11,
            )
            return dict(
                log_likelihood=float(np.log(width / sd) + peak + np.log(mass)),
                relative_error=float(error / mass),
            )
    lower, upper = (lower - mean) / sd, (upper - mean) / sd

    def density(z):
        return -0.5 * z * z - 0.5 * np.log(2 * np.pi) + log_likelihood(mean + sd * z)

    limits = max(lower, -40), min(upper, 40)
    if limits[0] >= limits[1]:
        raise ValueError("Independent mode search misses root support.")
    mode = minimize_scalar(lambda z: -density(z), method="bounded", bounds=limits)
    if not mode.success or abs(mode.x) > 39.9:
        raise ValueError("Independent reference mode needs a wider search.")
    peak = -mode.fun
    # Splitting at the mode avoids missing a concentrated integrand on an
    # infinite interval. Observation cutpoints are not integration bounds here.
    mass, error = 0.0, 0.0
    for a, b in ((lower, mode.x), (mode.x, upper)):
        value, err = quad(
            lambda z: np.exp(density(z) - peak), a, b, epsabs=1e-11, epsrel=1e-11
        )
        mass += value
        error += err
    return dict(
        log_likelihood=float(peak + np.log(mass)), relative_error=float(error / mass)
    )


def case_target(case, cuts):
    """Evaluate a star or Gaussian-collapsible clade from explicit branch inputs.

    In a clade case all observations lie below one ancestor; other branches are
    missing. Integrating its path from the root adds independent Brownian
    variance to the ancestor's marginal prior. This is a scalar Gaussian
    identity independent of the production non-star pruning calculation.
    """
    variance = case["stem"] + (
        case["root_sd"] ** 2 if case["root_fixed"] is None else 0.0
    )
    mean = case["root_mean"] if case["root_fixed"] is None else case["root_fixed"]
    return star_target(
        case["times"], case["states"], cuts, mean=mean, sd=np.sqrt(variance)
    )
