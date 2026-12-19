"""Exact OU mean/liability updates conditional on branch innovations.

For an edge, x[c] = a*x[p] + d*theta[regime] + residual. Moving selected
mean parameters by delta and x by w*delta preserves its residual when
w[c] = a*w[p] + d*selected[regime]. At fixed alpha the transformation has
unit Jacobian. Only the Normal mean-parameter priors and category constraints
remain in the conditional distribution of delta. Interleaving these draws
with the centered Gibbs updates targets the same posterior.
"""

import numpy as np

from toytree.utils import ToytreeError

JOINT_COUNTERS = (
    "optimum_joint_updates",
    "root_joint_updates",
    "shared_joint_updates",
    "joint_roundoff_corrections",
)


def mean_direction(model, selected, move_root):
    """Propagate one mean direction through the contracted tree in O(nodes).

    ``selected`` flags estimated optima that move together. A separately sampled
    root moves only when ``move_root`` is true; an optimum-tied root follows its
    selected optimum. Fixed parameters always have zero direction. Positive-edge
    arrays are in preorder, including after exact zero-edge contraction.
    """
    weights = np.zeros(model.ngroups)
    weights[model.root] = selected[model.root_regime] if model.root_tied else move_root
    incoming = model.d * selected[model.edge_regime]
    for edge, (parent, child) in enumerate(zip(model.edge_parent, model.edge_child)):
        weights[child] = model.a[edge] * weights[parent] + incoming[edge]
    return weights


def shift_conditional(model, values, cuts, selected, move_root, weights):
    """Return the exact Normal shift law and its intersection of category bounds.

    Each selected parameter contributes (mean-current)/sd**2 to the linear
    coefficient and 1/sd**2 to precision. Scale by the smallest variance before
    summing to avoid needlessly overflowing precisions for concentrated priors.
    The first cut, other cuts, diffusion and alpha stay fixed in these moves.
    """
    locations = list(
        np.asarray(model.priors["optimum_mean"])[selected] - model.optima[selected]
    )
    sds = list(np.asarray(model.priors["optimum_sd"])[selected])
    if move_root:
        locations.append(model.priors["root_mean"] - values[model.root])
        sds.append(model.priors["root_sd"])
    scale = min(sds)
    precision = (scale / np.asarray(sds)) ** 2
    mean = float(np.dot(precision, locations) / precision.sum())
    sd = float(scale / np.sqrt(precision.sum()))

    # These mean responses are nonnegative. Unobserved groups contribute
    # infinite bounds; fixed or numerically unaffected groups contribute none.
    lower, upper = model.intervals(cuts)
    active = weights > 0
    with np.errstate(over="ignore", divide="ignore"):
        lo = np.max((lower[active] - values[active]) / weights[active], initial=-np.inf)
        hi = np.min((upper[active] - values[active]) / weights[active], initial=np.inf)
    return mean, sd, float(lo), float(hi)


def _joint_shift(model, values, cuts, sampler, selected, move_root):
    """Draw one mean/liability shift, preserving fixed values and tied roots."""
    weights = mean_direction(model, selected, move_root)
    law = shift_conditional(model, values, cuts, selected, move_root, weights)
    delta = float(sampler.sample(*law))
    lower, upper = model.intervals(cuts)

    # Addition can round a draw onto an excluded upper boundary. Move the
    # scalar shift inward by representable steps, keeping the entire affine
    # direction intact; never clip individual liabilities independently.
    for attempt in range(9):
        proposed = values + weights * delta
        optima = model.optima + selected * delta
        if model.root_tied:
            proposed[model.root] = optima[model.root_regime]
        if (
            np.isfinite(proposed).all()
            and np.isfinite(optima).all()
            and np.all(proposed >= lower)
            and np.all(proposed < upper)
        ):
            model.set_process(model.alpha, optima)
            values[:] = proposed
            sampler.joint_roundoff_corrections += attempt
            return
        if not np.isfinite(proposed).all() or not np.isfinite(optima).all():
            break
        delta = np.nextafter(delta, 0.0)
    raise ToytreeError(
        "OU joint shift cannot preserve category support at floating-point "
        "precision; rescale liability or branch units."
    )


def update_joint_means(model, values, cuts, sampler):
    """Interleave individual and shared mean shifts with the centered sweep.

    There is one update per free optimum, one for a separately estimated root,
    and a shared update if at least two mean parameters are free. The latter
    allows a common movement without repeatedly conditioning on the other means.
    Each update uses one node-sized vector; no dense covariance is constructed.
    """
    active = np.flatnonzero(model.optimum_free)
    for index in active:
        selected = np.zeros(len(model.optima), dtype=bool)
        selected[index] = True
        _joint_shift(model, values, cuts, sampler, selected, False)
        sampler.optimum_joint_updates += 1
    free_root = model.root_model == "prior"
    if free_root:
        _joint_shift(
            model, values, cuts, sampler, np.zeros(len(model.optima), dtype=bool), True
        )
        sampler.root_joint_updates += 1
    if len(active) + free_root > 1:
        _joint_shift(model, values, cuts, sampler, model.optimum_free, free_root)
        sampler.shared_joint_updates += 1
