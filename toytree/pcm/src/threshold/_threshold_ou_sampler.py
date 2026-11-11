"""OU centered sweeps interleaved with mean and attraction/liability moves."""

import numpy as np

from toytree.pcm.src.threshold._threshold_ou_alpha import (
    ALPHA_JOINT_COUNTERS,
    update_joint_alpha,
)
from toytree.pcm.src.threshold._threshold_ou_moves import (
    JOINT_COUNTERS,
    update_joint_means,
)
from toytree.pcm.src.threshold._threshold_sampler import (
    TruncatedNormal as TruncatedNormal,
)
from toytree.pcm.src.threshold._threshold_sampler import (
    _initial_state as _bm_initial_state,
)
from toytree.pcm.src.threshold._threshold_sampler import (
    _update_gaps,
)
from toytree.utils import ToytreeError

OU_COUNTERS = (
    "alpha_proposals",
    "alpha_accepts",
    "alpha_invalid_proposals",
    "alpha_tuning_steps",
)


def prepare_sampler(sampler):
    """Initialize the small, fully checkpointed process-update state."""
    for name in OU_COUNTERS:
        setattr(sampler, name, 0)
    for name in JOINT_COUNTERS + ALPHA_JOINT_COUNTERS:
        setattr(sampler, name, 0)
    sampler.log_alpha_step = float(np.log(0.25))
    sampler.log_alpha_joint_step = float(np.log(0.25))


def _initial_state(model, sampler):
    """Use dispersed feasible starts, preserving exact category constraints."""
    values, logs, cuts = _bm_initial_state(model, sampler)
    alpha = model.alpha_input
    if alpha is None:
        alpha = np.exp(
            sampler.rng.normal(
                model.priors["log_alpha_mean"], min(1.0, model.priors["log_alpha_sd"])
            )
        )
    optima = model.optima.copy()
    lower, upper = model.intervals(cuts)
    for index in np.flatnonzero(model.optimum_free):
        lo, hi = (
            (lower[model.root], upper[model.root])
            if model.root_tied and index == model.root_regime
            else (-np.inf, np.inf)
        )
        optima[index] = sampler.sample(
            model.priors["optimum_mean"][index],
            model.priors["optimum_sd"][index],
            lo,
            hi,
        )
    model.set_process(alpha, optima)
    if model.root_tied:
        values[model.root] = optima[model.root_regime]
    if not np.isfinite(model.joint_log_density(values, logs)):
        raise ToytreeError(
            "Cannot initialize finite OU density; rescale units or priors."
        )
    return values, logs, cuts


def _sweep(model, values, logs, cuts, sampler, *, step, burnin):
    """Update liabilities, optima, log alpha and log gaps in paired order."""
    lower, upper = model.intervals(cuts)
    for groups in model.colors:
        means = model.conditional_means(values)
        values[groups] = sampler.sample(
            means[groups], model.conditional_sd[groups], lower[groups], upper[groups]
        )
    for index in np.flatnonzero(model.optimum_free):
        mean, sd, lo, hi = model.optimum_conditional(index, values, cuts)
        optima = model.optima.copy()
        optima[index] = sampler.sample(mean, sd, lo, hi)
        model.set_process(model.alpha, optima)
        if model.root_tied:
            values[model.root] = optima[model.root_regime]
    if model.alpha_input is None:
        previous = model.alpha
        log_density = model.joint_log_density(values, logs)
        if not np.isfinite(log_density):
            raise ToytreeError("Current OU chain state has nonfinite density.")
        accepted = False
        sampler.alpha_proposals += 1
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            proposal = np.exp(
                np.log(previous)
                + sampler.rng.normal(scale=np.exp(sampler.log_alpha_step))
            )
            try:
                model.set_process(proposal, model.optima)
                proposed_density = model.joint_log_density(values, logs)
            except (ToytreeError, FloatingPointError):
                proposed_density = -np.inf
            if np.isfinite(proposed_density):
                # The target prior and symmetric proposal both use log-alpha
                # coordinates. No extra alpha-coordinate Jacobian belongs here.
                accepted = (
                    np.log(sampler.rng.uniform()) < proposed_density - log_density
                )
            else:
                sampler.alpha_invalid_proposals += 1
        if accepted:
            sampler.alpha_accepts += 1
        else:
            model.set_process(previous, model.optima)
        if step < burnin:
            sampler.alpha_tuning_steps += 1
            gain = (sampler.alpha_tuning_steps + 10.0) ** -0.6
            sampler.log_alpha_step = float(
                np.clip(
                    sampler.log_alpha_step + gain * (float(accepted) - 0.44),
                    np.log(0.001),
                    np.log(3.0),
                )
            )
    if getattr(model, "sampler", "gibbs") == "blocked":
        update_joint_means(model, values, cuts, sampler)
        update_joint_alpha(model, values, cuts, sampler, step=step, burnin=burnin)
    return _update_gaps(model, values, logs, sampler) if model.free_thresholds else cuts


def counter_names(model):
    """Keep existing Gibbs checkpoint/diagnostic fields unchanged."""
    return OU_COUNTERS + (
        JOINT_COUNTERS + ALPHA_JOINT_COUNTERS
        if getattr(model, "sampler", "gibbs") == "blocked"
        else ()
    )


def checkpoint_state(model, sampler):
    """JSON-safe parameter and tuning state, alongside the existing latent arrays."""
    return dict(
        ou_alpha=model.alpha,
        ou_optima=model.optima.tolist(),
        log_alpha_step=sampler.log_alpha_step,
        **(
            {"log_alpha_joint_step": sampler.log_alpha_joint_step}
            if getattr(model, "sampler", "gibbs") == "blocked"
            else {}
        ),
        **{name: getattr(sampler, name) for name in counter_names(model)},
    )


def restore_state(model, sampler, state):
    """Restore only an already validated checkpoint, without consuming randomness."""
    model.set_process(state["ou_alpha"], state["ou_optima"])
    sampler.log_alpha_step = state["log_alpha_step"]
    if getattr(model, "sampler", "gibbs") == "blocked":
        sampler.log_alpha_joint_step = state["log_alpha_joint_step"]
    for name in counter_names(model):
        setattr(sampler, name, state[name])


def validate_checkpoint(model, state, burnin):
    """Reject process states that violate fixed parameters, shape or tuning rules."""
    alpha, optima = state["ou_alpha"], np.asarray(state["ou_optima"])
    if (
        type(alpha) not in (int, float)
        or not np.isfinite(alpha)
        or alpha <= 0
        or not isinstance(state["ou_optima"], list)
        or any(type(v) not in (int, float) for v in state["ou_optima"])
        or optima.shape != model.optima.shape
        or not np.isfinite(optima).all()
        or (model.alpha_input is not None and alpha != model.alpha_input)
    ):
        raise ValueError("Invalid OU process parameters in checkpoint.")
    for value, fixed in zip(optima, model.optimum_input):
        if fixed is not None and value != fixed:
            raise ValueError("OU checkpoint changes a fixed optimum.")
    count = state["completed"] if model.alpha_input is None else 0
    if (
        any(type(state[k]) is not int or state[k] < 0 for k in OU_COUNTERS)
        or state["alpha_proposals"] != count
        or state["alpha_accepts"] + state["alpha_invalid_proposals"] > count
        or state["alpha_tuning_steps"]
        != (min(state["completed"], burnin) if count else 0)
        or type(state["log_alpha_step"]) not in (int, float)
        or not np.isfinite(state["log_alpha_step"])
        or not np.log(0.001) <= state["log_alpha_step"] <= np.log(3.0)
    ):
        raise ValueError("Invalid OU counters or tuning in checkpoint.")
    model.set_process(alpha, optima)
    if getattr(model, "sampler", "gibbs") == "blocked":
        free = int(model.optimum_free.sum())
        root = int(model.root_model == "prior")
        expected = (free, root, int(free + root > 1))
        if any(type(state[k]) is not int or state[k] < 0 for k in JOINT_COUNTERS):
            raise ValueError("Invalid OU joint update counters in checkpoint.")
        if (
            any(
                state[name] != count * state["completed"]
                for name, count in zip(JOINT_COUNTERS[:3], expected)
            )
            or state["joint_roundoff_corrections"]
            > 8 * sum(expected) * state["completed"]
        ):
            raise ValueError("Invalid OU joint update counts in checkpoint.")

        if (
            any(type(state[k]) is not int or state[k] < 0 for k in ALPHA_JOINT_COUNTERS)
            or state["alpha_joint_proposals"] != count
            or sum(state[k] for k in ALPHA_JOINT_COUNTERS[1:4]) > count
            or state["alpha_joint_tuning_steps"]
            != (min(state["completed"], burnin) if count else 0)
            or type(state["log_alpha_joint_step"]) not in (int, float)
            or not np.isfinite(state["log_alpha_joint_step"])
            or not np.log(0.001) <= state["log_alpha_joint_step"] <= np.log(3.0)
        ):
            raise ValueError("Invalid OU joint alpha counters or tuning in checkpoint.")
