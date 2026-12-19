"""Independent Gaussian quadrature for star trees with several estimated cuts.

Integrates the proper root/log-gap prior against analytically marginalized tip
interval probabilities. No production threshold model, simulator, or sampler is
used. Tensor Gauss-Hermite nodes are processed in bounded blocks.
"""

import numpy as np
from scipy.special import ndtr, roots_hermitenorm


def star_multigap_moments(
    durations,
    states,
    nstates,
    *,
    root_mean=0.0,
    root_sd=1.0,
    root_fixed=None,
    log_gap_mean=-0.5,
    log_gap_sd=0.5,
    order=48,
    block_size=32768,
):
    """Integrate root, log-gap and cut moments under independent Normal priors.

    States are 0..K-1 or -1 for missing tips; strictly positive durations are
    required. The first cut is zero and diffusion is one. Returns evidence and
    posterior means/variances. Compare increasing orders before using a target;
    order differences measure numerical stability, not a certified error bound.
    """
    durations = np.asarray(durations, dtype=float)
    states = np.asarray(states, dtype=int)
    if durations.shape != states.shape or np.any(durations <= 0):
        raise ValueError("Reference requires matching states and positive durations.")
    ngaps = nstates - 2
    means = np.broadcast_to(log_gap_mean, (ngaps,))
    sds = np.broadcast_to(log_gap_sd, (ngaps,))
    if ngaps < 1 or np.any(sds <= 0) or root_sd <= 0:
        raise ValueError("Use at least three categories and proper Normal priors.")
    dimension = ngaps + int(root_fixed is None)
    nodes, weights = roots_hermitenorm(order)
    weights /= np.sqrt(2 * np.pi)
    names = ["root_liability"] + [f"log_gap[{i}]" for i in range(ngaps)]
    names += [f"threshold[{i}]" for i in range(1, nstates - 1)]
    total = np.zeros(1 + 2 * len(names))
    for start in range(0, order**dimension, block_size):
        indices = np.asarray(
            np.unravel_index(
                np.arange(start, min(start + block_size, order**dimension)),
                (order,) * dimension,
            )
        )
        weight = np.prod(weights[indices], axis=0)
        z = nodes[indices].T
        root = (
            root_mean + root_sd * z[:, 0]
            if root_fixed is None
            else np.full(len(z), root_fixed)
        )
        logs = means + sds * z[:, int(root_fixed is None) :]
        cuts = np.cumsum(np.exp(logs), axis=1)
        bounds = np.column_stack(
            (np.full(len(z), -np.inf), np.zeros(len(z)), cuts, np.full(len(z), np.inf))
        )
        for duration, state in zip(durations, states):
            if state < 0:
                continue
            a = (bounds[:, state] - root) / np.sqrt(duration)
            b = (bounds[:, state + 1] - root) / np.sqrt(duration)
            # Tail reflection avoids subtracting two CDF values near one.
            weight *= np.where(a > 0, ndtr(-a) - ndtr(-b), ndtr(b) - ndtr(a))
        quantities = np.column_stack((root, logs, cuts))
        total[0] += weight.sum()
        total[1 : 1 + len(names)] += weight @ quantities
        total[1 + len(names) :] += weight @ (quantities**2)
    if total[0] <= 0:
        raise ValueError("Reference evidence is not positive.")
    first = total[1 : 1 + len(names)] / total[0]
    second = total[1 + len(names) :] / total[0]
    return dict(
        evidence=float(total[0]),
        order=order,
        means=dict(zip(names, first)),
        variances=dict(zip(names, second - first**2)),
    )


CASES = [
    dict(
        name="four_free_root",
        durations=[0.6, 1.1, 1.8, 2.3],
        states=[0, 1, 2, 3],
        nstates=4,
    ),
    dict(
        name="five_fixed_root",
        durations=[0.6, 1.1, 1.8, 2.3, 1.5],
        states=[0, 1, 2, 3, 4],
        nstates=5,
        root_fixed=0.4,
    ),
    dict(
        name="five_free_root_missing",
        durations=[0.6, 1.1, 1.8, 2.3, 1.5],
        states=[0, 1, -1, 3, 4],
        nstates=5,
    ),
]
