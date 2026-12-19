#!/usr/bin/env python

"""Lambda metric to calculate phylogenetic signal in trait values.

Pagel's Lambda is used to quantify phylogenetic signal in trait
evolution...

A λ transformation multiplies all internal branches by a constant (λ)
while adjusting terminal edges to preserve each original root-to-tip
distance, including on non-ultrametric trees.

Example
-------
>>> tree = toytree.rtree.unittree(ntips=25, treeheight=1.0, seed=123)
>>> traits = tree.pcm.simulate_multivariate_continuous_trait(
...     model="bm", params=np.diag([0.1, 0.001]), seed=123, tips_only=True
... )
>>> phylogenetic_signal_lambda(tree, traits.X1)
>>> # {'lambda': ..., 'P-value': ..., ...}
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Sequence, Union

import numpy as np
from scipy.linalg import LinAlgError, cho_factor, cho_solve
from scipy.optimize import OptimizeResult, minimize, minimize_scalar
from scipy.stats import chi2

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import tip_values, validate_tree
from toytree.pcm.src._shared.utils import _validate_features
from toytree.pcm.src._shared.validation import validate_positive_int
from toytree.pcm.src._shared.vcv import get_vcv_matrix_from_tree
from toytree.utils import ToytreeError

if TYPE_CHECKING:
    from toytree.core import ToyTree

__all__ = [
    "phylogenetic_signal_lambda",
    # "max_λ",
    # "edges_scale_by_lambda"
]


@add_subpackage_method(PhyloCompAPI)
def phylogenetic_signal_lambda(
    tree: ToyTree,
    data: Union[str, Sequence[float]],
    error: Union[str, Sequence[float]] = None,
    intervals: int = 25,
) -> dict[str, float]:
    """Return Pagel's lambda measurement of phylogenetic signal.

    This is Pagel's covariance lambda, not penalized-likelihood smoothing
    lambda. Data and standard errors must be complete finite tip vectors;
    Series/single-column DataFrames align by exact node identity, whereas
    arrays are positional in tip order. Duplicate identities are rejected.
    Standard errors are nonnegative and in trait units. Branch durations must
    be finite and nonnegative. With error, C = sig2 V_lambda + diag(error**2)
    and the known error variance is not rescaled. Mean/root state is profiled
    by GLS. Without error, the diffusion scale is also profiled. Constant
    traits are rejected; singular parameter values have infinite negative
    log likelihood. intervals is an integer >= 2 controlling optimization
    starts/subintervals. Permissible lambda boundaries are evaluated; results
    add converged, optimizer_message and boundary. The LR p-value uses the
    conventional chi-square(1) reference and is not a calibrated boundary or
    small-sample test. Weak signal can leave lambda poorly identified.

    The lambda statistic is estimated by ML on a transformed
    variance-covariance matrix. By default the search bounds are
    [0, max_λ(tree)], and thus the estimate can be >1 on some trees.

    Parameters
    ----------
    tree: ToyTree
        A tree with edge lengths.
    data: str | Sequence[float]
        Continuous trait values.
    error: str | Sequence[float]
        Optional standard errors measured on trait values.
    intervals: int
        Number of deterministic grid points for subinterval searches without
        error, or optimization starts with error. Must be at least two.

    Returns
    -------
    dict[str, float]
        A dict with keys:
        ["lambda", "P-value", "LR_test", "log-likelihood_λ", "log-likelihood_λ0"].
        Also includes lambda_bounds, identifiable, converged, optimizer_message,
        boundary, and null_converged. If lambda is structurally unidentifiable
        (no shared covariance, or fitted process variance zero), lambda=0 is
        a representative value, identifiable=False, and P-value is NaN.
        This flag does not diagnose all forms of weak identification.
        If standard errors are included, fitted process variance "sig2" is
        also returned. No finite fitted/null likelihood raises ToytreeError;
        an unconverged optimization has no reported test p-value.

    Example
    -------
    >>> tree = toytree.rtree.unittree(ntips=25, treeheight=1.0, seed=123)
    >>> traits = tree.pcm.simulate_multivariate_continuous_trait(
    ...     model="bm", params=np.diag([0.1, 0.001]), seed=123, tips_only=True
    ... )
    >>> phylogenetic_signal_lambda(tree, traits.X1)
    >>> # {'lambda': ..., 'P-value': ..., ...}
    """
    intervals = validate_positive_int(intervals, "intervals")
    if intervals < 2:
        raise ToytreeError("intervals must be at least 2.")
    x = tip_values(tree, data)
    if x.size < 2 or np.ptp(x) == 0:
        raise ToytreeError(
            "Lambda is undefined for constant traits or fewer than two tips."
        )
    if error is None:
        return _phylogenetic_signal_λ(tree, x, intervals)
    e = tip_values(tree, error, name="error", nonnegative=True)
    return _phylogenetic_signal_λ_w_se(tree, x, e, intervals)


def _phylogenetic_signal_λ(
    tree: ToyTree, x: np.ndarray, intervals: int = 20
) -> dict[str, float]:
    """Return Pagel's λ measurement of phylogenetic signal.

    See docstring in `phylogenetic_signal_lambda`.
    """
    # get ntips and the variance-covariance matrix from tree
    V = get_vcv_matrix_from_tree(tree)

    # estimate optimal λ that maximizes loglik
    maxλ = max_λ(tree)
    res = _estimate_λ(x, V, maxλ, intervals=intervals)
    λ = res.x
    λ_nll = float(res.fun)

    # calculate logLik at λ=0 exactly
    λ_0_nll = _likelihood_λ(0.0, V, x)

    if not np.isfinite(λ_nll) or not np.isfinite(λ_0_nll):
        raise ToytreeError(
            "No finite lambda likelihood: check zero-length paths, trait values, "
            "and observation errors. No diagonal jitter was added."
        )

    # likelihood-ratio test
    λ_loglik = -λ_nll
    λ_0_loglik = -λ_0_nll
    lr_stat = max(0.0, 2.0 * (λ_loglik - λ_0_loglik))
    df_diff = 1
    pval = chi2.sf(lr_stat, df_diff)

    identifiable = bool(np.any(V - np.diag(np.diag(V))))
    converged = bool(res.success)
    if not identifiable or not converged:
        pval = np.nan
    message = (
        str(res.message)
        if identifiable
        else "lambda unidentifiable: no shared covariance"
    )

    # return as a dict
    return {
        "lambda": λ,
        "converged": converged,
        "null_converged": True,
        "lambda_bounds": (0.0, maxλ),
        "identifiable": identifiable,
        "optimizer_message": message,
        "boundary": bool(λ == 0 or λ == maxλ),
        "P-value": pval,
        "LR_test": lr_stat,
        "log-likelihood_λ": λ_loglik,
        "log-likelihood_λ0": λ_0_loglik,
    }


def _phylogenetic_signal_λ_w_se(
    tree: ToyTree, x: np.ndarray, e: np.ndarray, intervals: int = 20
) -> dict[str, float]:
    """Return Pagel's λ measurement of phylogenetic signal.

    See docstring in `phylogenetic_signal_lambda`.
    """
    # get ntips and the variance-covariance matrix from tree
    ntips = tree.ntips
    V = get_vcv_matrix_from_tree(tree)

    # validate proper trait format returned as float array
    x = _validate_features(x, max_dim=1, size=ntips)
    error = _validate_features(e, max_dim=1, size=ntips)

    #
    E = np.diag(error**2)
    maxλ = max_λ(tree)

    # estimate optimal λ that maximizes loglik with measure error
    res = _estimate_λ_and_e(x, V, E, maxλ, intervals=intervals)
    λ, sigma2 = res.x
    λ_nll = float(res.fun)

    # calculate logLik at λ=0 exactly while optimizing sigma2 only.
    res0 = _estimate_sigma2_given_λ(x, V, E, λ=0.0)
    λ_0_nll = float(res0.fun)
    # The alternative contains the exact null; keep the better valid candidate.
    if λ_0_nll < λ_nll:
        λ, sigma2, λ_nll = 0.0, float(res0.x), λ_0_nll
        res = OptimizeResult(
            x=np.array([λ, sigma2]),
            fun=λ_nll,
            success=res0.success,
            message="lambda zero null optimum",
        )

    if not np.isfinite(λ_nll) or not np.isfinite(λ_0_nll):
        raise ToytreeError(
            "No finite lambda likelihood: check zero-length paths, trait values, "
            "and observation errors. No diagonal jitter was added."
        )

    # likelihood-ratio test
    λ_loglik = -λ_nll
    λ_0_loglik = -λ_0_nll
    lr_stat = max(0.0, 2.0 * (λ_loglik - λ_0_loglik))
    df_diff = 1
    pval = chi2.sf(lr_stat, df_diff)

    identifiable = bool(np.any(V - np.diag(np.diag(V))) and sigma2 > 0)
    converged = bool(res.success and res0.success)
    if not identifiable:
        λ = 0.0
    if not identifiable or not converged:
        pval = np.nan
    message = (
        str(res.message)
        if identifiable
        else "lambda unidentifiable: no shared process covariance"
    )

    # return as a dict
    return {
        "lambda": λ,
        "converged": converged,
        "null_converged": bool(res0.success),
        "lambda_bounds": (0.0, maxλ),
        "identifiable": identifiable,
        "optimizer_message": message,
        "boundary": bool(λ == 0 or λ == maxλ),
        "P-value": pval,
        "LR_test": lr_stat,
        "log-likelihood_λ": λ_loglik,
        "log-likelihood_λ0": λ_0_loglik,
        "sig2": sigma2,
    }


def _λ_transform(V: np.ndarray, λ: float) -> np.ndarray:
    """Return a copy with off-diagonal covariance scaled by lambda."""
    V = V.copy()
    mask = ~np.eye(V.shape[0], dtype=np.bool_)
    V[mask] *= λ
    return V


def _likelihood_λ(theta: float, V: np.ndarray, y: float) -> float:
    """Return -log likelihood given a test lambda parameter.

    Parameters
    ----------
    theta: np.ndarray
        A test value for the lambda parameter.
    V: np.ndarray
        The original variance-covariance matrix.
    y: np.ndarray
        The trait data in idx order.
    """
    C = _λ_transform(V, theta)
    return _profiled_gaussian_nll(y, C)


def _likelihood_λ_w_se(
    params: tuple[float, float], V: np.ndarray, y: float, E: np.ndarray
) -> float:
    """Return -log likelihood given a test lambda parameter.

    Parameters
    ----------
    theta: np.ndarray
        A test value for the lambda parameter.
    sigma: np.ndarray
        A test value for the error.
    V: np.ndarray
        The original variance-covariance matrix.
    y: np.ndarray
        The trait data in idx order.
    """
    theta, sigma = params
    if not np.isfinite(sigma) or sigma < 0:
        return np.inf
    C = sigma * _λ_transform(V, theta) + E
    return _profiled_gaussian_nll(y, C, profile_scale=False)


def _likelihood_sigma2_given_λ(
    sigma: float, λ: float, V: np.ndarray, y: np.ndarray, E: np.ndarray
) -> float:
    """Return NLL with λ fixed and sigma2 free."""
    if not np.isfinite(sigma) or sigma < 0:
        return np.inf
    C = sigma * _λ_transform(V, λ) + E
    return _profiled_gaussian_nll(y, C, profile_scale=False)


def _profiled_gaussian_nll(
    y: np.ndarray, C: np.ndarray, *, profile_scale=True
) -> float:
    """Return profiled Gaussian NLL with GLS mean and sigma2 MLE."""
    y = np.asarray(y, dtype=float)
    # Profile a centered response to avoid loss of precision from large offsets.
    y = y - y[0]
    C = np.asarray(C, dtype=float)
    n = y.size
    if C.shape != (n, n):
        return np.inf

    if not np.isfinite(C).all() or not np.isfinite(y).all():
        return np.inf
    try:
        cho, lower = cho_factor(C, lower=True, check_finite=False)
    except (LinAlgError, ValueError):
        return np.inf

    ones = np.ones(n, dtype=float)
    ic_y = cho_solve((cho, lower), y, check_finite=False)
    ic_1 = cho_solve((cho, lower), ones, check_finite=False)
    denom = float(ones @ ic_1)
    if (not np.isfinite(denom)) or denom <= 0:
        return np.inf

    mu_hat = float((ones @ ic_y) / denom)
    resid = y - mu_hat
    quad = float(resid @ cho_solve((cho, lower), resid, check_finite=False))
    if (not np.isfinite(quad)) or quad < 0:
        return np.inf

    if profile_scale and quad <= 0:
        return np.inf
    sigma2_hat = quad / n if profile_scale else 1.0
    logdet = 2.0 * np.sum(np.log(np.diag(cho)))
    if not np.isfinite(logdet):
        return np.inf
    # Profiled NLL includes n*log(sigma2_hat), unlike the old implementation.
    return 0.5 * (
        n * np.log(2.0 * np.pi) + logdet + n * np.log(sigma2_hat) + quad / sigma2_hat
    )


def _estimate_λ(x: np.ndarray, V: np.ndarray, maxλ: float, intervals: int) -> float:
    """Return best fitting λ estimated in intervals by ML."""
    # get intervals between 0-max(λ)
    ivals = np.linspace(0, maxλ, intervals)

    # get max λ in each interval
    fits = [
        OptimizeResult(
            x=v, fun=_likelihood_λ(v, V, x), success=True, message="boundary"
        )
        for v in (0.0, maxλ)
    ]
    for i, _ in enumerate(ivals[:-1]):
        start, stop = ivals[i], ivals[i + 1]
        fit = minimize_scalar(
            _likelihood_λ,
            args=(V, x),
            bounds=(start, stop),
            method="bounded",
        )
        fits.append(fit)

    # return fit for interval with max loglik
    logliks = [i.fun if np.isfinite(i.fun) else np.inf for i in fits]
    lidx = logliks.index(min(logliks))
    return fits[lidx]


def _estimate_λ_and_e(
    x: np.ndarray, V: np.ndarray, E: np.ndarray, maxλ: float, intervals: int
) -> float:
    """Return best fitting λ estimated in intervals by ML."""
    # Optimize dimensionless rate to avoid sensitivity to branch time units.
    scale = max(float(np.var(x)) / float(np.mean(np.diag(V))), np.finfo(float).tiny)

    def objective(params):
        return _likelihood_λ_w_se((params[0], params[1] * scale), V, x, E)

    fits = []
    for lam in np.linspace(0, maxλ, intervals):
        fit = minimize(
            objective, [lam, 1.0], bounds=[(0, maxλ), (0, None)], method="L-BFGS-B"
        )
        fit.x[1] *= scale
        fits.append(fit)
    for lam in (0.0, maxλ):
        rate_fit = _estimate_sigma2_given_λ(x, V, E, lam)
        fits.append(
            OptimizeResult(
                x=np.array([lam, rate_fit.x]),
                fun=rate_fit.fun,
                success=rate_fit.success,
                message="lambda boundary",
            )
        )
    return min(fits, key=lambda fit: fit.fun if np.isfinite(fit.fun) else np.inf)


def _estimate_sigma2_given_λ(
    x: np.ndarray, V: np.ndarray, E: np.ndarray, λ: float
) -> float:
    """Return best fitting sigma2 with λ fixed."""
    scale = max(float(np.var(x)) / float(np.mean(np.diag(V))), np.finfo(float).tiny)

    def objective(rate):
        return _likelihood_sigma2_given_λ(rate * scale, λ, V, x, E)

    upper = 1.0
    while upper < 1e8 and objective(upper * 2) < objective(upper):
        upper *= 2
    fit = minimize_scalar(objective, bounds=(0.0, upper * 2), method="bounded")
    if objective(0.0) <= fit.fun:
        fit = OptimizeResult(
            x=0.0, fun=objective(0.0), success=True, message="zero process variance"
        )
    fit.x *= scale
    return fit


####################################################################
def max_λ(tree: ToyTree) -> float:
    """Return the max lambda for a given tree.

    The max value is a >1 lambda value at which the new internal
    node dists contain a dist value that leaves no room for a tip
    (untransformed) edge to still be positive, creating a neg. edge.
    """
    validate_tree(tree)
    times = np.zeros(tree.nnodes)
    for node in tree.traverse("preorder"):
        if node.up is not None:
            times[node.idx] = times[node.up.idx] + node.dist
    ratios = [
        times[node.idx] / times[node.up.idx]
        for node in tree[: tree.ntips]
        if times[node.up.idx] > 0
    ]
    # On a star, every covariance lambda gives the same covariance.
    return float(min(ratios)) if ratios else 1.0


def edges_transform_lambda(tree: ToyTree, λ: float, inplace: bool = False) -> ToyTree:
    """Return tree with transformed by Pagel's lambda.

    All internal edge lengths are multiplied by lambda and tip edge
    lengths are extended to maintain their original distance from the
    tree root.
    """
    # select tree or copy
    tree = tree if inplace else tree.copy()

    # get node distances on the orig tree
    dists1 = tree.distance.get_node_distance_matrix()[-1]

    # multiply internal edges by lambda
    for node in tree[tree.ntips :]:
        node._dist *= λ

    # get node distances on new transformed tree
    dists2 = tree.distance.get_node_distance_matrix()[-1]

    # extend tips to original distance from root
    for node in tree[: tree.ntips]:
        node._dist += dists1[node._idx] - dists2[node._idx]

    # update new tree heights
    tree._update()
    return tree

    # res = phylogenetic_signal_lambda(tree, error, error, intervals=25)
    # print(res)

    # maxλ = max_λ(tree)
    # V = tree.pcm.get_vcv_matrix_from_tree()
    # x = trait.values
    # E = error ** 2
    # print(_likelihood_λ(0.9, V, x))
    # print(_likelihood_λ_w_se((0.9, 0.1), V, x, E))
    # print(_likelihood_λ_w_se((0.9, 0.01), V, x, E))
    # print(_likelihood_λ_w_se((0.94, 0.003), V, x, E))
    # print(_likelihood_λ_w_se((1.096, 4.05e-3), V, x, E))


#### X
# Phylogenetic signal lambda : 1.0174
# logL(lambda) : 81.0235
# LR(lambda=0) : 7.51733
# P-value (based on LR test) : 0.00611082

#### se
# Phylogenetic signal lambda : 1.06847
# logL(lambda) : 204.894
# LR(lambda=0) : 11.2749
# P-value (based on LR test) : 0.000785623
