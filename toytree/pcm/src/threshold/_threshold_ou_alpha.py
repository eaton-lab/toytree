"""Noncentered OU attraction updates at fixed standardized branch innovations.

For each positive edge, z = (x_child - a*x_parent - d*theta) / sqrt(v).
At a proposed alpha, propagate the same z from the unchanged root. The triangular
liability transformation has log Jacobian 0.5*sum(log(v_new)-log(v_old)). This
cancels the Gaussian transition normalization; standardized quadratic terms are
unchanged. With fixed root, optima and cutpoints, only the log-alpha Normal prior
and category support enter the Metropolis ratio. The proposal is symmetric in
log-alpha coordinates, so no additional alpha-coordinate Jacobian is needed.
"""

import numpy as np

from toytree.pcm.src.threshold._threshold_ou_model import affine_ou
from toytree.utils import ToytreeError

ALPHA_JOINT_COUNTERS = (
    "alpha_joint_proposals",
    "alpha_joint_accepts",
    "alpha_joint_invalid_proposals",
    "alpha_joint_support_rejections",
    "alpha_joint_tuning_steps",
)


def transport_innovations(model, values, alpha):
    """Return transformed liabilities and log Jacobian without mutating the model.

    The contracted tree contains one positive incoming edge per nonroot group,
    in preorder. Root liabilities, whether fixed, independently sampled or tied
    to an optimum, stay unchanged. Exact zero-edge identities are thus preserved.
    No covariance matrix or numerical matrix factorization is needed.
    """
    if not np.isfinite(alpha) or alpha <= 0:
        raise ToytreeError("Proposed OU attraction is not positive and finite.")
    a, d, variance = affine_ou(alpha, model.edge_time)
    if not np.isfinite(variance).all() or np.any(variance <= 0):
        raise ToytreeError("Proposed OU transition variance is not representable.")
    innovations = (
        values[model.edge_child] - model.a * values[model.edge_parent] - model.b
    ) / np.sqrt(model.v)
    increments = d * model.optima[model.edge_regime] + np.sqrt(variance) * innovations
    proposed = values.copy()
    for edge, (parent, child) in enumerate(zip(model.edge_parent, model.edge_child)):
        proposed[child] = a[edge] * proposed[parent] + increments[edge]
    if not np.isfinite(proposed).all():
        raise ToytreeError("Proposed OU liabilities are not representable.")
    log_jacobian = 0.5 * np.sum(np.log(variance) - np.log(model.v))
    return proposed, float(log_jacobian)


def update_joint_alpha(model, values, cuts, sampler, *, step, burnin):
    """Interleave an innovation-coordinate move with the existing centered move.

    This move has its own proposal scale, adapted only during discarded burnin.
    Failed proposals never modify the live process or liability arrays. Invalid
    arithmetic and ordinary category-support rejection are reported separately.
    Fixed-alpha calls consume no random numbers and perform no adaptation.
    """
    if model.alpha_input is not None:
        return
    sampler.alpha_joint_proposals += 1
    previous = np.log(model.alpha)
    proposed_log = previous + sampler.rng.normal(
        scale=np.exp(sampler.log_alpha_joint_step)
    )
    accepted = False
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        alpha = np.exp(proposed_log)
        try:
            proposed, _ = transport_innovations(model, values, alpha)
        except (ToytreeError, FloatingPointError):
            sampler.alpha_joint_invalid_proposals += 1
        else:
            lower, upper = model.intervals(cuts)
            if np.any(proposed < lower) or np.any(proposed >= upper):
                sampler.alpha_joint_support_rejections += 1
            else:
                mean, sd = model.priors["log_alpha_mean"], model.priors["log_alpha_sd"]
                # Difference of Normal log densities; product form avoids
                # subtracting two nearly equal squared standardized coordinates.
                ratio = (
                    -0.5
                    * ((proposed_log - previous) / sd)
                    * ((proposed_log - mean) / sd + (previous - mean) / sd)
                )
                if np.isfinite(ratio):
                    accepted = np.log(sampler.rng.uniform()) < ratio
                else:
                    sampler.alpha_joint_invalid_proposals += 1
                if accepted:
                    model.set_process(alpha, model.optima)
                    values[:] = proposed
                    sampler.alpha_joint_accepts += 1
    if step < burnin:
        sampler.alpha_joint_tuning_steps += 1
        gain = (sampler.alpha_joint_tuning_steps + 10.0) ** -0.6
        sampler.log_alpha_joint_step = float(
            np.clip(
                sampler.log_alpha_joint_step + gain * (float(accepted) - 0.44),
                np.log(0.001),
                np.log(3.0),
            )
        )
