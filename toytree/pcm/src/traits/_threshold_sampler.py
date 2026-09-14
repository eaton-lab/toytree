"""Exact conditional draws and Gibbs updates for ordered BM liabilities."""

import numpy as np
from scipy.special import log_ndtr, ndtri_exp

from toytree.pcm.src.sim._utils import get_rng, validate_positive_int
from toytree.pcm.src.traits._threshold_model import cuts_from_log_gaps
from toytree.utils import ToytreeError


def _open_uniform(rng, size):
    """Exclude a floating-point zero instead of clipping its quantile probability."""
    values = rng.random(size)
    zero = values == 0
    while np.any(zero):
        values[zero] = rng.random(int(zero.sum()))
        zero = values == 0
    return values


def _support_roundoff(values, lower, upper):
    """Correct only representational boundary roundoff in [lower, upper) draws."""
    if not np.isfinite(values).all():
        raise ToytreeError(
            "Liability draws overflow; rescale liability or branch units."
        )
    below, above = values < lower, values >= upper
    changed = below | above
    if not changed.any():
        return 0
    boundary = np.where(below, lower, upper)
    scale = np.maximum(np.abs(values[changed]), np.abs(boundary[changed]))
    tolerance = 8 * np.maximum(np.nextafter(0.0, 1.0), np.finfo(float).eps * scale)
    if np.any(np.abs(values[changed] - boundary[changed]) > tolerance):
        raise ToytreeError(
            "A conditional update left its allowed interval beyond numerical roundoff."
        )
    values[below] = lower[below]
    values[above] = np.nextafter(upper[above], lower[above])
    if (
        not np.isfinite(values).all()
        or np.any(values < lower)
        or np.any(values >= upper)
    ):
        raise ToytreeError(
            "No finite representable liability fits the required interval; "
            "rescale units."
        )
    return int(changed.sum())


class TruncatedNormal:
    """Sample truncated normals with log quantiles and exact tail rejection.

    Exponential proposals in far tails are anchored at the physical boundary,
    avoiding loss of a small excess when mean + sd*z cancels large values.
    Uniform rejection handles narrow central intervals whose CDF difference
    cannot be represented. Rejection is internal to a conditional draw, not a
    Metropolis acceptance rate for the phylogenetic sampler.
    """

    def __init__(self, rng):
        self.rng = rng
        self.proposals = 0
        self.rejections = 0
        self.roundoff_corrections = 0

    def sample(self, mean, sd, lower, upper):
        """Return independent Normal(mean, sd) draws restricted to [lower, upper)."""
        mean, sd, lower, upper = np.broadcast_arrays(
            *[np.asarray(x, dtype=float) for x in (mean, sd, lower, upper)]
        )
        shape = mean.shape
        mean, sd, lower, upper = [v.ravel() for v in (mean, sd, lower, upper)]
        if (
            not np.isfinite(mean).all()
            or not np.isfinite(sd).all()
            or np.any(sd <= 0)
            or np.isnan(lower).any()
            or np.isnan(upper).any()
            or np.any(lower >= upper)
        ):
            raise ToytreeError(
                "Conditional Normal means/SDs must be finite "
                "with sd > 0 and lower < upper."
            )
        result = np.empty(mean.size)
        unbounded = np.isneginf(lower) & np.isposinf(upper)
        result[unbounded] = mean[unbounded] + sd[unbounded] * self.rng.normal(
            size=int(unbounded.sum())
        )
        self.proposals += int(unbounded.sum())
        with np.errstate(over="ignore", invalid="ignore"):
            a, b = (lower - mean) / sd, (upper - mean) / sd
        right = ~unbounded & (a >= 1)
        left = ~unbounded & (b <= -1)
        for mask, reflected in [(right, False), (left, True)]:
            pending = np.flatnonzero(mask)
            if not len(pending):
                continue
            tail = -b if reflected else a
            if not np.isfinite(tail[pending]).all():
                raise ToytreeError(
                    "Conditional tail location exceeds floating-point range; "
                    "rescale units."
                )
            rate = np.ones(mean.size)
            rate[pending] = tail[pending] / 2 + np.hypot(tail[pending] / 2, 1.0)
            with np.errstate(over="ignore", invalid="ignore"):
                width = (upper - lower) / sd
            for _ in range(10000):
                if not len(pending):
                    break
                with np.errstate(over="ignore", under="ignore"):
                    mass = -np.expm1(-rate[pending] * width[pending])
                excess = (
                    -np.log1p(-_open_uniform(self.rng, len(pending)) * mass)
                    / rate[pending]
                )
                accepted = (
                    np.log(_open_uniform(self.rng, len(pending)))
                    < -0.5 * (excess - 1 / rate[pending]) ** 2
                )
                self.proposals += len(pending)
                self.rejections += int((~accepted).sum())
                chosen = pending[accepted]
                if reflected:
                    result[chosen] = upper[chosen] - sd[chosen] * excess[accepted]
                else:
                    result[chosen] = lower[chosen] + sd[chosen] * excess[accepted]
                pending = pending[~accepted]
            if len(pending):
                raise ToytreeError("Conditional tail rejection did not finish.")
        middle = ~(unbounded | right | left)
        with np.errstate(over="ignore", invalid="ignore"):
            width = (upper - lower) / sd
        narrow = middle & np.isfinite(lower) & np.isfinite(upper) & (width <= 1.0)
        pending = np.flatnonzero(narrow)
        mode = np.clip(np.zeros(mean.size), a, b)
        for _ in range(10000):
            if not len(pending):
                break
            candidate = lower[pending] + _open_uniform(self.rng, len(pending)) * (
                upper[pending] - lower[pending]
            )
            z = (candidate - mean[pending]) / sd[pending]
            log_acceptance = -0.5 * (z - mode[pending]) * (z + mode[pending])
            accepted = np.log(_open_uniform(self.rng, len(pending))) < log_acceptance
            self.proposals += len(pending)
            self.rejections += int((~accepted).sum())
            result[pending[accepted]] = candidate[accepted]
            pending = pending[~accepted]
        if len(pending):
            raise ToytreeError("Conditional central rejection did not finish.")
        body = np.flatnonzero(middle & ~narrow)
        if len(body):
            low, high = log_ndtr(a[body]), log_ndtr(b[body])
            log_mass = high + np.log(-np.expm1(low - high))
            u = _open_uniform(self.rng, len(body))
            log_p = np.logaddexp(low, np.log(u) + log_mass)
            log_q = np.logaddexp(log_ndtr(-b[body]), np.log1p(-u) + log_mass)
            z = np.where(log_p < log_q, ndtri_exp(log_p), -ndtri_exp(log_q))
            result[body] = mean[body] + sd[body] * z
            self.proposals += len(body)
        self.roundoff_corrections += _support_roundoff(result, lower, upper)
        return result.reshape(shape)


def sampling_controls(nchains, nsteps, burnin, thin):
    """Validate chain counts and enough retained draws to calculate diagnostics."""
    from numbers import Integral

    nchains = validate_positive_int(nchains, "nchains")
    nsteps = validate_positive_int(nsteps, "nsteps")
    thin = validate_positive_int(thin, "thin")
    if nchains < 2:
        raise ToytreeError(
            "Use at least two independent chains for convergence diagnostics; "
            "four are recommended."
        )
    if (
        isinstance(burnin, (bool, np.bool_))
        or not isinstance(burnin, Integral)
        or burnin < 0
    ):
        raise ToytreeError("burnin must be a nonnegative integer.")
    if burnin >= nsteps:
        raise ToytreeError("nsteps includes burnin and must be greater than burnin.")
    saved_steps = np.arange(int(burnin) + 1, nsteps + 1, thin)
    if len(saved_steps) < 20:
        raise ToytreeError(
            "Retain at least 20 draws per chain after burnin/thinning; "
            "substantially more are needed for inference."
        )
    return nchains, nsteps, int(burnin), thin, saved_steps


def _initial_state(model, sampler):
    """Draw dispersed feasible starts; these are discarded through warmup."""
    rng = sampler.rng
    logs = np.array([])
    if model.free_thresholds:
        logs = rng.normal(model.priors["log_gap_mean"], model.priors["log_gap_sd"])
        cuts = cuts_from_log_gaps(logs)
        state = model.observed[model.root]
        if model.root_fixed is not None and state >= 1:
            gaps = np.exp(logs)
            root = model.root_fixed
            count = state - 1
            if count and gaps[:count].sum() >= root:
                gaps[:count] *= rng.uniform(0.1, 0.9) * root / gaps[:count].sum()
            if state < model.nstates - 1:
                lower = gaps[:count].sum()
                if lower + gaps[count] <= root:
                    gaps[count] = (
                        root
                        - lower
                        + rng.uniform(0.1, 1.0) * max(gaps[count], abs(root))
                    )
            logs = np.log(gaps)
            cuts = cuts_from_log_gaps(logs)
    else:
        cuts = model.fixed_thresholds
    lower, upper = model.intervals(cuts)
    values = np.empty(model.ngroups)
    for group in model.preorder:
        if group == model.root:
            values[group] = (
                model.root_fixed
                if model.root_fixed is not None
                else sampler.sample(
                    model.priors["root_mean"],
                    model.priors["root_sd"],
                    lower[group],
                    upper[group],
                )
            )
        else:
            values[group] = sampler.sample(
                values[model.parent[group]],
                np.sqrt(model.incoming_time[group]),
                lower[group],
                upper[group],
            )
    if np.any(values < lower) or np.any(values >= upper):
        raise ToytreeError("Could not initialize a feasible liability/threshold state.")
    return values, logs, cuts


def _update_gaps(model, values, logs, sampler):
    """Gibbs sample each Normal log gap from all affected cut constraints."""
    maximum = np.full(model.nstates, -np.inf)
    minimum = np.full(model.nstates, np.inf)
    observed = model.observed >= 0
    np.maximum.at(maximum, model.observed[observed], values[observed])
    np.minimum.at(minimum, model.observed[observed], values[observed])
    cut_lower = np.maximum.accumulate(maximum)[:-1]
    cut_upper = np.minimum.accumulate(minimum[::-1])[::-1][1:]
    for index in range(len(logs)):
        gaps = np.exp(logs)
        gaps[index] = 0.0
        base = np.r_[0.0, np.cumsum(gaps)][index + 1 :]
        lower = max(0.0, float(np.max(cut_lower[index + 1 :] - base)))
        upper = float(np.min(cut_upper[index + 1 :] - base))
        log_lower = np.log(lower) if lower > 0 else -np.inf
        log_upper = np.log(upper) if upper > 0 else -np.inf
        # Gap lower constraints are strict; do not replace infinite limits.
        if np.isfinite(log_lower):
            log_lower = np.nextafter(log_lower, np.inf)
        previous = logs[index]
        for _ in range(100):
            logs[index] = sampler.sample(
                model.priors["log_gap_mean"][index],
                model.priors["log_gap_sd"][index],
                log_lower,
                log_upper,
            )
            candidate = cuts_from_log_gaps(logs)
            lo, hi = model.intervals(candidate)
            if not (np.any(values < lo) or np.any(values >= hi)):
                break
            # A rounded cut must not alter a fixed root or any conditioned liability.
            # Check that this is only roundoff, then redraw the conditional gap.
            checked = values.copy()
            sampler.roundoff_corrections += _support_roundoff(checked, lo, hi)
            logs[index] = previous
        else:
            raise ToytreeError(
                "No representable gap draw preserves the observed intervals."
            )
    return cuts_from_log_gaps(logs)


def _sweep(model, values, logs, cuts, sampler):
    """Two graph colours, a root translation, one subtree translation, then gaps."""
    lower, upper = model.intervals(cuts)
    for groups in model.colors:
        means = model.conditional_means(values)
        values[groups] = sampler.sample(
            means[groups], model.conditional_sd[groups], lower[groups], upper[groups]
        )
    if model.root_fixed is None:
        delta = sampler.sample(
            model.priors["root_mean"] - values[model.root],
            model.priors["root_sd"],
            np.max(lower - values),
            np.min(upper - values),
        )
        values += delta
        sampler.roundoff_corrections += _support_roundoff(values, lower, upper)
    if len(model.subtree_roots):
        group = model.subtree_roots[sampler.rng.integers(len(model.subtree_roots))]
        indices = model.subtree(group)
        delta = sampler.sample(
            values[model.parent[group]] - values[group],
            np.sqrt(model.incoming_time[group]),
            np.max(lower[indices] - values[indices]),
            np.min(upper[indices] - values[indices]),
        )
        values[indices] += delta
        sampler.roundoff_corrections += _support_roundoff(values, lower, upper)
    return _update_gaps(model, values, logs, sampler) if model.free_thresholds else cuts


def sample_chains(model, *, nchains=4, nsteps=10000, burnin=2000, thin=1, seed=None):
    """Sample independent chains, retaining incomplete draws and failure records."""
    nchains, nsteps, burnin, thin, steps = sampling_controls(
        nchains, nsteps, burnin, thin
    )
    rng = get_rng(seed)
    seeds = rng.integers(0, np.iinfo(np.uint64).max, size=nchains, dtype=np.uint64)
    liabilities = np.full((nchains, len(steps), model.ngroups), np.nan)
    thresholds = np.full((nchains, len(steps), model.nstates - 1), np.nan)
    records = []
    for chain, chain_seed in enumerate(seeds):
        sampler = TruncatedNormal(np.random.default_rng(int(chain_seed)))
        saved = 0
        completed = 0
        error = None
        try:
            values, logs, cuts = _initial_state(model, sampler)
            for step in range(nsteps):
                cuts = _sweep(model, values, logs, cuts, sampler)
                completed = step + 1
                if step >= burnin and (step - burnin) % thin == 0:
                    liabilities[chain, saved] = values
                    thresholds[chain, saved] = cuts
                    saved += 1
        except (ToytreeError, FloatingPointError, ValueError) as exc:
            error = f"{type(exc).__name__}: {exc}"
        records.append(
            dict(
                chain=chain,
                seed=int(chain_seed),
                completed_sweeps=completed,
                retained_draws=saved,
                error=error,
                conditional_proposals=sampler.proposals,
                conditional_rejections=sampler.rejections,
                roundoff_corrections=sampler.roundoff_corrections,
            )
        )
    return dict(
        group_liability_draws=liabilities,
        threshold_draws=thresholds,
        chain_diagnostics=records,
        sample_steps=steps,
        chain_seeds=tuple(int(s) for s in seeds),
    )
