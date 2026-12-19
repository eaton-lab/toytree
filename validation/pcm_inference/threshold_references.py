"""Independent one-dimensional Gaussian integration for threshold star trees.

These references do not import the production threshold model or sampler.
They evaluate moderate known-cut examples, not arbitrary large-tree evidence.
"""

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr


def star_root_moments(
    durations,
    states,
    thresholds,
    *,
    root_mean=0.0,
    root_sd=2.0,
    sigma2=1.0,
    root_interval=(-np.inf, np.inf),
):
    """Integrate a proper Gaussian root against independent conditional tip events.

    State -1 means missing. The optional root interval supports posterior
    root-category probabilities as a ratio of two calls. A zero root SD fixes
    the root. Zero edge durations impose exact interval constraints on it.
    Returned moments are None when the observations have probability zero.
    """
    durations = np.asarray(durations, dtype=float)
    states = np.asarray(states, dtype=int)
    edges = np.asarray([-np.inf, *thresholds, np.inf])
    lower, upper = root_interval
    positive = []
    for duration, state in zip(durations, states):
        if state < 0:
            continue
        lo, hi = edges[state : state + 2]
        variance = sigma2 * duration
        if variance == 0:
            lower, upper = max(lower, lo), min(upper, hi)
        else:
            positive.append((lo, hi, np.sqrt(variance)))
    if lower >= upper:
        return dict(probability=0.0, mean=None, variance=None)

    def likelihood(root):
        value = 1.0
        for lo, hi, sd in positive:
            a, b = (lo - root) / sd, (hi - root) / sd
            value *= ndtr(-a) - ndtr(-b) if a > 0 else ndtr(b) - ndtr(a)
        return value

    if root_sd == 0:
        probability = likelihood(root_mean) if lower <= root_mean < upper else 0.0
        return dict(
            probability=float(probability),
            mean=root_mean if probability else None,
            variance=0.0 if probability else None,
        )
    lo, hi = (lower - root_mean) / root_sd, (upper - root_mean) / root_sd

    def integrand(z):
        density = np.exp(-z * z / 2) / np.sqrt(2 * np.pi)
        return density * likelihood(root_mean + root_sd * z) * np.array([1.0, z, z * z])

    values, error = quad_vec(integrand, lo, hi, epsabs=1e-12, epsrel=1e-11)
    mass = values[0]
    if mass <= 0:
        return dict(probability=0.0, mean=None, variance=None)
    zmean = values[1] / mass
    variance = root_sd**2 * (values[2] / mass - zmean**2)
    return dict(
        probability=float(mass),
        mean=float(root_mean + root_sd * zmean),
        variance=float(variance),
        quadrature_error=float(error),
    )


def fixed_root_gap_moments(
    durations,
    states,
    *,
    root=0.0,
    log_gap_mean=0.0,
    log_gap_sd=1.0,
    log_gap_interval=(-np.inf, np.inf),
):
    """Integrate a three-category star's single free gap at a known root.

    Diffusion is one, cuts are (0, exp(log_gap)), and the log gap has a proper
    Normal prior. State -1 is missing. This independent scalar integral checks
    free-cut sampling without importing production model or sampler functions.
    Returns log-gap and gap moments and unnormalized category evidence;
    restricting log_gap_interval gives event probabilities as evidence ratios.
    """
    durations = np.asarray(durations, dtype=float)
    states = np.asarray(states, dtype=int)
    lower, upper = log_gap_interval
    # Zero-edge states impose exact constraints on the fixed root and free gap.
    for duration, state in zip(durations, states):
        if duration != 0 or state < 0:
            continue
        if (
            state == 0
            and root >= 0
            or state > 0
            and root < 0
            or state == 2
            and root == 0
        ):
            return dict(probability=0.0)
        if root > 0 and state == 1:
            lower = max(lower, np.log(root))
        if state == 2:
            upper = min(upper, np.log(root))
    if lower >= upper:
        return dict(probability=0.0)
    lo, hi = (lower - log_gap_mean) / log_gap_sd, (upper - log_gap_mean) / log_gap_sd

    def integrand(z):
        log_gap = log_gap_mean + log_gap_sd * z
        gap = np.exp(log_gap) if log_gap < np.log(np.finfo(float).max) else np.inf
        probability = 1.0
        bounds = [-np.inf, 0.0, gap, np.inf]
        for duration, state in zip(durations, states):
            if duration == 0 or state < 0:
                continue
            a, b = (np.array(bounds[state : state + 2]) - root) / np.sqrt(duration)
            probability *= ndtr(-a) - ndtr(-b) if a > 0 else ndtr(b) - ndtr(a)
        if probability == 0:
            return np.zeros(5)
        log_density = -z * z / 2 - np.log(2 * np.pi) / 2 + np.log(probability)
        return np.exp(log_density + np.array([0.0, 0.0, 0.0, log_gap, 2 * log_gap])) * (
            np.array([1.0, log_gap, log_gap**2, 1.0, 1.0])
        )

    values, error = quad_vec(integrand, lo, hi, epsabs=1e-12, epsrel=1e-11)
    mass = values[0]
    if mass <= 0:
        return dict(probability=0.0)
    means = values / mass
    return dict(
        probability=float(mass),
        log_gap_mean=float(means[1]),
        log_gap_variance=float(means[2] - means[1] ** 2),
        gap_mean=float(means[3]),
        gap_variance=float(means[4] - means[3] ** 2),
        quadrature_error=float(error),
    )
