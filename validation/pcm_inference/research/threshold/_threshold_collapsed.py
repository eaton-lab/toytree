"""Private terminal-marginalized threshold sampler for controlled experiments.

The target contains Gaussian densities on retained edges, the root/log-gap
priors, observed retained-node interval constraints, and Gaussian interval
probabilities for observed terminal groups. Missing terminals integrate to one.
Every update conditions only on retained liabilities and gaps. Terminal draws
are regenerated last and never used by the next collapsed transition. Thus this
is an ordinary sampler on a marginal target followed by conditional augmentation,
not an arbitrary reordering of the original Gibbs conditionals.
"""

import numpy as np

from toytree.pcm.src.threshold._threshold_model import cuts_from_log_gaps
from toytree.pcm.src.threshold._threshold_probabilities import log_normal_interval
from toytree.utils import ToytreeError

VERSION = "terminal-slice-v1"


class CollapsedGeometry:
    """Geometry after contracting zero edges and integrating nonroot leaves."""

    def __init__(self, model):
        self.terminal = np.array(
            [g for g in model.preorder if g != model.root and not model.children[g]],
            dtype=int,
        )
        terminal_set = set(self.terminal)
        self.retained = np.array(
            [g for g in model.preorder if g not in terminal_set], dtype=int
        )
        self.observed_terminal = self.terminal[model.observed[self.terminal] >= 0]
        self.edges = np.flatnonzero(~np.isin(model.edge_child, self.terminal))
        self.neighbors = {}
        self.terminal_children = {}
        self.sd = {}
        self.weights = {}
        self.root_weight = {}
        for group in self.retained:
            children = model.children[group]
            self.terminal_children[group] = np.array(
                [g for g in children if g in self.observed_terminal], dtype=int
            )
            adjacent = [g for g in children if g not in self.terminal]
            times = [model.incoming_time[g] for g in adjacent]
            if model.parent[group] >= 0:
                adjacent.append(model.parent[group])
                times.append(model.incoming_time[group])
            prior = group == model.root and model.root_fixed is None
            if prior:
                times.append(model.priors["root_sd"] ** 2)
            self.neighbors[group] = np.asarray(adjacent, dtype=int)
            if times:
                scale = min(times)
                weights = scale / np.asarray(times)
                total = weights.sum()
                self.sd[group] = np.sqrt(scale / total)
                self.weights[group] = weights[: len(adjacent)] / total
                self.root_weight[group] = weights[-1] / total if prior else 0.0


def terminal_log_mass(model, groups, values, cuts):
    """Observed terminal events given their parents; no sampled tips enter."""
    if not len(groups):
        return 0.0
    bounds = np.r_[-np.inf, cuts, np.inf]
    states = model.observed[groups]
    mean = values[model.parent[groups]]
    sd = np.sqrt(model.incoming_time[groups])
    return float(
        log_normal_interval(
            (bounds[states] - mean) / sd, (bounds[states + 1] - mean) / sd
        ).sum()
    )


def collapsed_log_density(model, values, logs, geometry=None):
    """Marginal log density in retained-liability/log-gap coordinates.

    Includes normalizing constants for reference comparisons. Terminal entries
    in values may be arbitrary; only retained entries belong to this density.
    """
    geo = geometry if geometry is not None else CollapsedGeometry(model)
    try:
        cuts = (
            cuts_from_log_gaps(logs)
            if model.free_thresholds
            else model.fixed_thresholds
        )
    except ToytreeError:
        return -np.inf
    lo, hi = model.intervals(cuts)
    x = values[geo.retained]
    if (
        not np.isfinite(x).all()
        or np.any(x < lo[geo.retained])
        or np.any(x >= hi[geo.retained])
    ):
        return -np.inf
    if model.root_fixed is not None and values[model.root] != model.root_fixed:
        return -np.inf
    edges = geo.edges
    times = model.edge_time[edges]
    z = (values[model.edge_child[edges]] - values[model.edge_parent[edges]]) / np.sqrt(
        times
    )
    result = -0.5 * np.sum((np.log(2 * np.pi) + np.log(times)) + z * z)
    if model.root_fixed is None:
        sd = model.priors["root_sd"]
        z = (values[model.root] - model.priors["root_mean"]) / sd
        result += -0.5 * (np.log(2 * np.pi) + 2 * np.log(sd) + z * z)
    if model.free_thresholds:
        sd = np.asarray(model.priors["log_gap_sd"])
        z = (logs - model.priors["log_gap_mean"]) / sd
        result += -0.5 * np.sum(np.log(2 * np.pi) + 2 * np.log(sd) + z * z)
    return float(result + terminal_log_mass(model, geo.observed_terminal, values, cuts))


def _slice(current, log_density, width, rng, lower=-np.inf, upper=np.inf):
    """Univariate stepping-out slice update with a randomized finite step budget.

    Randomly divide 64 expansion steps between the two ends (Neal's finite-m
    rule). Shrink about the original point, never accept an out-of-slice value.
    Numerical exhaustion is an explicit failure, not a silently frozen chain.
    """
    from validation.pcm_inference.research.threshold._threshold_sampler import (
        _open_uniform,
    )

    initial = log_density(current)
    if not np.isfinite(initial):
        raise ToytreeError("Collapsed slice started outside finite posterior support.")
    height = initial + np.log(_open_uniform(rng, 1)[0])
    raw_left = current - width * rng.random()
    left, right = max(lower, raw_left), min(upper, raw_left + width)
    left_steps = int(rng.integers(64))
    right_steps = 63 - left_steps
    while left_steps and left > lower and log_density(left) > height:
        left = max(lower, left - width)
        left_steps -= 1
    while right_steps and right < upper and log_density(right) > height:
        right = min(upper, right + width)
        right_steps -= 1
    for _ in range(1000):
        proposed = left + _open_uniform(rng, 1)[0] * (right - left)
        if (
            np.isfinite(proposed)
            and lower <= proposed < upper
            and log_density(proposed) >= height
        ):
            return proposed
        if proposed < current:
            left = proposed
        else:
            right = proposed
    raise ToytreeError(
        "Collapsed slice shrinkage exhausted; inspect units and support."
    )


def collapsed_sweep(model, values, logs, cuts, sampler):
    """Update retained liabilities, then gaps, then draw augmented terminals."""
    geo = model._collapsed_geometry
    lo, hi = model.intervals(cuts)
    for group in geo.retained:
        if group == model.root and model.root_fixed is not None:
            continue
        mean = (
            np.dot(geo.weights[group], values[geo.neighbors[group]])
            + geo.root_weight[group] * model.priors["root_mean"]
        )
        sd = geo.sd[group]
        children = geo.terminal_children[group]
        if not len(children):
            values[group] = sampler.sample(mean, sd, lo[group], hi[group])
            continue

        def density(value):
            # Candidate mutations are confined to this retained coordinate.
            values[group] = value
            return -0.5 * ((value - mean) / sd) ** 2 + terminal_log_mass(
                model, children, values, cuts
            )

        current = values[group]
        values[group] = _slice(current, density, sd, sampler.rng, lo[group], hi[group])

    if model.free_thresholds:
        for index in range(len(logs)):
            # Gaps use the marginal target, never constraints from regenerated
            # terminal draws. Retained observed groups still impose hard bounds.
            current = logs[index]

            def gap_density(value):
                logs[index] = value
                return collapsed_log_density(model, values, logs, geo)

            logs[index] = _slice(
                current, gap_density, model.priors["log_gap_sd"][index], sampler.rng
            )
        cuts = cuts_from_log_gaps(logs)
    lo, hi = model.intervals(cuts)
    groups = geo.terminal
    values[groups] = sampler.sample(
        values[model.parent[groups]],
        np.sqrt(model.incoming_time[groups]),
        lo[groups],
        hi[groups],
    )
    return cuts
