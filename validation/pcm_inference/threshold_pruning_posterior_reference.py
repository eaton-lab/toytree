"""Independent finite-domain Gaussian integration over roots and threshold gaps.

No production threshold model, pruning kernel, simulator, or interval helper is
used. Outer log-gap quadrature is independent of conditional root quadrature;
both orders and the prior-domain width are compared before accepting targets.
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, roots_legendre


def integrate(case, *, order=48, root_order=48, tail_sd=9.0, log_upper=None):
    """Integrate evidence, gap/cut moments and ancestral probabilities.

    Cases specify a star or an observed clade on a missing-outside tree. The
    ancestral prior variance is root variance plus the clade stem. Root and
    gap priors are proper Gaussian; a supplied root_fixed removes root-prior
    variance. log_upper=(index, value) restricts one log gap for CDF targets.
    The first threshold is zero. Finite prior bounds are explicit and never
    selected from the production sampler's output.
    """
    g = case["nstates"] - 2
    pm, ps = case["log_gap_mean"], case["log_gap_sd"]
    mean = case["root_mean"] if case.get("root_fixed") is None else case["root_fixed"]
    variance = case.get("stem", 0.0) + (
        case["root_sd"] ** 2 if case.get("root_fixed") is None else 0.0
    )
    sd = np.sqrt(variance)
    if sd == 0 and g > 1:
        raise ValueError(
            "Fixed-root multi-gap category domains need a separate reference."
        )
    nodes, weights = roots_legendre(order)
    grids, masses = [], []
    upper_limits = (
        dict([log_upper]) if isinstance(log_upper, tuple) else (log_upper or {})
    )
    for index in range(g):
        low, high = -tail_sd, tail_sd
        if index in upper_limits:
            high = min(high, (upper_limits[index] - pm) / ps)
        if high <= low:
            return dict(evidence=0.0)
        # With a fixed positive root its category changes exactly at gap=root.
        # Split this discontinuity, including when a zero edge observes the root.
        breaks = [low, high]
        if sd == 0 and mean > 0:
            crossing = (np.log(mean) - pm) / ps
            if low < crossing < high:
                breaks.insert(1, crossing)
        parts, part_masses = [], []
        for left, right in zip(breaks[:-1], breaks[1:]):
            z = left + (right - left) / 2 * (nodes + 1)
            parts.append(pm + ps * z)
            part_masses.append(
                (right - left) / 2 * weights * np.exp(-0.5 * z * z) / np.sqrt(2 * np.pi)
            )
        grids.append(np.concatenate(parts))
        masses.append(np.concatenate(part_masses))
    k = g + 2
    names = (
        [f"log_gap[{i}]" for i in range(g)]
        + [f"threshold[{i+1}]" for i in range(g)]
        + ["ancestor"]
    )
    total = np.zeros(1 + 2 * len(names) + k)
    pairs = [(i, j) for i in range(g) for j in range(i + 1, g)]
    cross_total = np.zeros(len(pairs))
    root_nodes, root_weights = roots_legendre(root_order)
    shape = tuple(len(grid) for grid in grids)
    size = int(np.prod(shape))
    for start in range(0, size, 256):
        index = np.asarray(
            np.unravel_index(np.arange(start, min(start + 256, size)), shape)
        )
        logs = np.stack([grids[i][index[i]] for i in range(g)], axis=1)
        prior_mass = np.prod(np.stack([masses[i][index[i]] for i in range(g)]), axis=0)
        cuts = np.column_stack((np.zeros(len(logs)), np.cumsum(np.exp(logs), axis=1)))
        bounds = np.column_stack(
            (np.full(len(logs), -np.inf), cuts, np.full(len(logs), np.inf))
        )
        if sd:
            edges = np.clip(bounds, mean - tail_sd * sd, mean + tail_sd * sd)
            half = np.diff(edges, axis=1) / 2
            root = edges[:, :-1, None] + half[:, :, None] * (root_nodes + 1)
            root = root.reshape(len(logs), -1)
            z = (root - mean) / sd
            weight = (half[:, :, None] * root_weights).reshape(len(logs), -1)
            weight *= np.exp(-0.5 * z * z) / (sd * np.sqrt(2 * np.pi))
            categories = np.repeat(np.arange(k), root_order)[None, :]
        else:
            root = np.full((len(logs), 1), mean)
            weight = np.ones_like(root)
            categories = (root >= cuts).sum(axis=1)[:, None]
        for duration, state in zip(case["times"], case["states"]):
            if state < 0:
                continue
            a, b = bounds[:, state, None], bounds[:, state + 1, None]
            if duration == 0:
                weight *= (root >= a) & (root < b)
                continue
            a, b = (a - root) / np.sqrt(duration), (b - root) / np.sqrt(duration)
            weight *= np.where(a > 0, ndtr(-a) - ndtr(-b), ndtr(b) - ndtr(a))
        weight *= prior_mass[:, None]
        marginal = weight.sum(axis=1)
        quantities = np.column_stack((logs, cuts[:, 1:]))
        for q, (i, j) in enumerate(pairs):
            cross_total[q] += marginal @ (logs[:, i] * logs[:, j])
        first = np.r_[marginal @ quantities, np.sum(weight * root)]
        second = np.r_[marginal @ (quantities**2), np.sum(weight * root**2)]
        probabilities = np.array(
            [np.sum(weight * (categories == state)) for state in range(k)]
        )
        total += np.r_[marginal.sum(), first, second, probabilities]
    mass = total[0]
    if not np.isfinite(mass) or mass <= 0:
        raise ValueError("Independent posterior evidence is not representable.")
    n = len(names)
    first, second = total[1 : 1 + n] / mass, total[1 + n : 1 + 2 * n] / mass
    return dict(
        evidence=float(mass),
        cross={
            f"log_gap[{i}]*log_gap[{j}]": float(cross_total[q] / mass)
            for q, (i, j) in enumerate(pairs)
        },
        means=dict(zip(names, first)),
        seconds=dict(zip(names, second)),
        probabilities=(total[-k:] / mass).tolist(),
        relative_prior_tail=float(2 * (g + int(sd > 0)) * ndtr(-tail_sd) / mass),
    )


def reference(case, *, orders=(48, 64), root_orders=(48, 64), tails=(9.0, 10.0)):
    """Check independent resolution/domain changes and compute marginal quantiles."""
    calculations = []
    for tail in tails:
        for order, root_order in zip(orders, root_orders):
            result = integrate(case, order=order, root_order=root_order, tail_sd=tail)
            calculations.append(
                dict(order=order, root_order=root_order, tail_sd=tail, **result)
            )
    final = calculations[-1]
    changes = []
    for a, b in (
        (calculations[0], calculations[1]),
        (calculations[2], calculations[3]),
        (calculations[1], calculations[3]),
    ):
        changes.append(
            max(
                abs(a["evidence"] - b["evidence"]) / b["evidence"],
                max(abs(a["means"][n] - b["means"][n]) for n in b["means"]),
                max(abs(a["seconds"][n] - b["seconds"][n]) for n in b["seconds"]),
                np.max(np.abs(np.array(a["probabilities"]) - b["probabilities"])),
                max(
                    (abs(a["cross"][n] - b["cross"][n]) for n in b["cross"]), default=0
                ),
            )
        )
    if max(changes) > 2e-7 or final["relative_prior_tail"] > 1e-10:
        raise ValueError(f"Independent posterior reference unresolved: {changes}")
    quantiles = {}
    for index in range(case["nstates"] - 2):
        values = []
        for p in (0.025, 0.5, 0.975):

            def cdf(value):
                return (
                    integrate(
                        case,
                        order=orders[-1],
                        root_order=root_orders[-1],
                        tail_sd=tails[-1],
                        log_upper=(index, value),
                    )["evidence"]
                    / final["evidence"]
                )

            q = brentq(
                lambda value: cdf(value) - p,
                case["log_gap_mean"] - 8 * case["log_gap_sd"],
                case["log_gap_mean"] + 8 * case["log_gap_sd"],
                xtol=1e-9,
            )
            # Check the restricted-domain CDF with the other quadrature order.
            check = (
                integrate(
                    case,
                    order=orders[0],
                    root_order=root_orders[0],
                    tail_sd=tails[-1],
                    log_upper=(index, q),
                )["evidence"]
                / final["evidence"]
            )
            if abs(check - p) > 2e-7:
                raise ValueError("Independent quantile quadrature unresolved.")
            values.append(float(q))
        quantiles[f"log_gap[{index}]"] = values
    joint = None
    if case["nstates"] == 4:
        upper = {i: quantiles[f"log_gap[{i}]"][1] for i in range(2)}
        joint = (
            integrate(
                case,
                order=orders[-1],
                root_order=root_orders[-1],
                tail_sd=tails[-1],
                log_upper=upper,
            )["evidence"]
            / final["evidence"]
        )
        check = (
            integrate(
                case,
                order=orders[0],
                root_order=root_orders[0],
                tail_sd=tails[-1],
                log_upper=upper,
            )["evidence"]
            / final["evidence"]
        )
        if abs(joint - check) > 2e-7:
            raise ValueError("Independent joint CDF unresolved.")
    return dict(
        joint_median_probability=joint,
        target=final,
        quantiles=quantiles,
        changes=list(map(float, changes)),
        calculations=calculations,
    )
