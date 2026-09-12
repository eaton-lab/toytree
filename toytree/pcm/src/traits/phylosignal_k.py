#!/usr/bin/env python

"""Metrics to calculate phylogenetic signal in trait values.

Blomberg's K is used to quantify phylogenetic signal in trait evolution
relative to a Brownian motion model. Values of K>1 indicate relatives
are more similar than expected, whereas K<1 indicates that they are
less similar than expected. Permutations can be used to perform
a significance test.

Example
-------
>>> tree = toytree.rtree.unittree(ntips=24, seed=123)
>>> trait = tree.pcm.simulate_continuous_brownian([1.0], tips_only=True, seed=123)
>>> kstat = phylogenetic_signal_k(tree=tree, data=trait, nsims=1000)
>>> # {'K': 0.9857885, 'P-value': 0.002, 'permutations': 1000}

References
----------
The original description of the K statistic:
__Blomberg, S. P., T. Garland Jr., and A. R. Ives (2003) Testing for
phylogenetic signal in comparative data: Behavioral traits are more
labile. Evolution, *57*, 717-745.__

Extension to conduct hypothesis tests and incorporate sampling error:
__Ives, A. R., P. E. Midford, and T. Garland Jr. (2007) Within-species
variation and measurement error in phylogenetic comparative biology.
Systematic Biology, *56*, 252-270.__

Extension to multivariate measure of K:
__Dean C. Adams, A Generalized K Statistic for Estimating Phylogenetic
Signal from Shape and Other High-Dimensional Multivariate Data,
Systematic Biology, Volume 63, Issue 5, September 2014, Pages 685–697,
https://doi.org/10.1093/sysbio/syu030__

__Philipp Mitteroecker, Michael L Collyer, Dean C Adams, Exploring Phylogenetic
Signal in Multivariate Phenotypes by Maximizing Blomberg’s K, Systematic
Biology, 2024;, syae035, https://doi.org/10.1093/sysbio/syae035__

__Adams, D. C. (2014). A generalized K statistic for estimating
phylogenetic signal from shape and other high-dimensional multivariate
data. Systematic biology, 63(5), 685-697.__
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Sequence, Union

import numpy as np
from scipy.optimize import minimize_scalar

from toytree.utils import ToytreeError
from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._inference_utils import tip_values, cholesky
from toytree.pcm.src.sim._utils import get_rng, RNGSeed
from toytree.pcm.src.vcv import get_vcv_matrix_from_tree

if TYPE_CHECKING:
    from toytree.core import ToyTree


__all__ = ["phylogenetic_signal_k"]


@add_subpackage_method(PhyloCompAPI)
def phylogenetic_signal_k(
    tree: ToyTree,
    data: Union[str, Sequence[float]],
    error: Union[str, Sequence[float]] = None,
    nsims: int = 1000,
    *,
    seed: RNGSeed = None,
) -> dict[str, float]:
    """Return Blomberg's K measurement of phylogenetic signal.

    The K statistic is standardized by the expectation under the
    Brownian motion model of evolution so that K<1 indicates that
    relatives resemble each other less than expected under the model
    (perhaps due to adaptive evolution); whereas K>1 indicates that
    close relatives are more similar than expected under the model.

    Parameters
    ----------
    tree: ToyTree
        A tree with edge lengths.
    data: str | Sequence[float]
        Complete finite tip traits. Series or single-column DataFrames align by
        exact node name/index; unlabeled sequences follow tree tip order.
        Duplicate identities and constant traits are rejected.
    error: str | Sequence[float]
        Optional finite nonnegative standard errors, in trait units, aligned
        like data. The error-aware K uses a fitted process variance and the
        established n/(n-1) rate correction; it is not a model-parameter CI.
    nsims: int
        Non-negative number of permutations; 0 skips the test. P-values use
        (exceedances + 1)/(nsims + 1). Trait/error pairs are permuted together.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence or None
        Keyword-only random stream, using the simulation RNG contract. A
        Generator advances in place; integer seeds reproduce permutations.

    Returns
    -------
    dict[str, float]
        A dict with keys: ["K", "P-value", "permutations"]. It can also
        include additional items if standard errors are included which
        will estimate the variance parameter "sig2".

    Example
    -------
    >>> tree = toytree.rtree.unittree(ntips=10, seed=123, treeheight=2.0)
    >>> data = tree.pcm.simulate_continuous_trait("bm", params=1.0, tips_only=True)
    >>> tree.pcm.phylogenetic_signal_k(tree, data)
    >>> # {"K": ..., "P-value": ..., ...}
    """
    if (
        isinstance(nsims, (bool, np.bool_))
        or not isinstance(nsims, (int, np.integer))
        or nsims < 0
    ):
        raise ValueError("nsims must be a non-negative integer.")
    rng = get_rng(seed)
    x = tip_values(tree, data)
    if x.size < 2 or np.ptp(x) == 0:
        raise ValueError("K is undefined for constant traits or fewer than two tips.")
    if error is None:
        return _phylogenetic_signal_k(tree, x, nsims, rng)
    e = tip_values(tree, error, name="error", nonnegative=True)
    return _phylogenetic_signal_k_with_se(tree, x, e, nsims, rng)


def _phylogenetic_signal_k(
    tree: ToyTree, x: np.ndarray, nsims: int, rng=None
) -> dict[str, float]:
    """Return Blomberg's K measurement of phylogenetic signal.

    See docstring in `phylogenetic_signal_k`.
    """
    # get variance-covariance matrix from tree
    V = get_vcv_matrix_from_tree(tree)
    cholesky(V)

    # calculate K statistic
    kstat = _calculate_k(x, V)

    # [optional] permutation test
    if nsims:
        pval = _permutation_test_k(nsims, x, V, kstat, rng)

    # return as a dict
    return {
        "K": kstat,
        "P-value": np.nan if not nsims else pval,
        "permutations": np.nan if not nsims else nsims,
    }


def _phylogenetic_signal_k_with_se(
    tree: ToyTree, x: np.ndarray, e: np.ndarray, nsims: int, rng=None
) -> dict[str, float]:
    """Calculate phylogenetic signal (K) with measurement error.

    This involves fitting a ML model to estimate the rate ...
    """
    # get variance-covariance matrix from tree
    V = get_vcv_matrix_from_tree(tree)
    cholesky(V)

    # calculate K stat w/ error
    IV = np.linalg.inv(V)
    E = np.diag(e**2)
    kstat, sig2, loglik, conv = _calculate_k_with_se(x, V, IV, E)

    # [optional] permutation test statistic
    if nsims:
        pval = _permutation_test_k_with_se(nsims, x, V, IV, e, kstat, rng)

    # return as a dict
    return {
        "K": kstat,
        "P-value": pval if nsims else np.nan,
        "permutations": nsims if nsims else np.nan,
        "log-likelihood": -loglik,
        "sig2": sig2,
        "convergence": conv,
    }


def _calculate_k(x: np.ndarray, V: np.ndarray, IV: np.ndarray = None) -> float:
    """Return K statistic calculated for data x and variance-covariance matrix V."""
    # compute PGLS mean (root state)
    n = x.size
    IV = IV if IV is not None else np.linalg.inv(V)
    a = np.sum(IV @ x) / np.sum(IV)

    # calculate K statistic
    num = (x - a).T @ (x - a) / ((x - a).T @ IV @ (x - a))
    dnm = (np.sum(V.diagonal()) - n / np.sum(IV)) / (n - 1)
    return num / dnm


def _calculate_k_with_se(
    x: np.ndarray, V: np.ndarray, IV: np.ndarray, E: np.ndarray
) -> tuple[float, float]:
    """Return K statistic and estimated sigma2 when measurement error is used."""
    # start using no error vcv
    a = np.sum(IV @ x) / np.sum(IV)
    n = x.size

    # constrain optimization by setting a max on sigma2
    term = x - a
    max_sig2 = (term.T @ IV @ term) / n

    # maximum likelihood model fitting
    res = minimize_scalar(
        lambda fraction: _likelihood_k(fraction * max_sig2, V, E, x),
        bounds=(0, 1),
        method="bounded",
        # options=dict(maxiter=1000, xatol=1e-10, disp=0),
    )
    # logger.debug(estimate)
    # logger.debug(f"\n{pd.Series(model_fit)}")

    # get rate parameter
    fraction = min(
        [0.0, 1.0, res.x], key=lambda f: _likelihood_k(f * max_sig2, V, E, x)
    )
    rate_ml = fraction * max_sig2
    sig2 = rate_ml * (n / (n - 1))

    # get VCV w/ rate scalar
    Ve = sig2 * V + E

    # calculate K using optimized Ve
    IVe = np.linalg.inv(Ve)
    a = np.sum(IVe @ x) / np.sum(IVe)
    num = (x - a).T @ (x - a) / ((x - a).T @ IVe @ (x - a))
    dnm = (np.sum(Ve.diagonal()) - n / np.sum(IVe)) / (n - 1)
    return num / dnm, sig2, _likelihood_k(rate_ml, V, E, x), res.success


def _permutation_test_k(size: int, x: np.ndarray, V: np.ndarray, k: float, rng=None):
    """Return p-value from permutations as a test statistic."""
    kstats = np.zeros(size)
    rng = get_rng(rng)
    for i in range(size):
        _x = rng.choice(x, size=x.size, replace=False)
        kstats[i] = _calculate_k(_x, V)

    # the proportion of permutations w/ k_ > k
    return (np.sum(kstats >= k) + 1) / (kstats.size + 1)


def _permutation_test_k_with_se(
    size: int,
    x: np.ndarray,
    V: np.ndarray,
    IV: np.ndarray,
    error: np.ndarray,
    k: float,
    rng=None,
):
    """Return p-value from permutations as a test statistic."""
    kstats = np.zeros(size)
    rng = get_rng(rng)
    for i in range(size):
        order = rng.choice(range(x.size), size=x.size, replace=False)
        _x = x[order]
        _e = error[order]
        _E = np.diag(_e**2)
        kstats[i], _, _, _ = _calculate_k_with_se(_x, V, IV, _E)

    # the proportion of permutations w/ k_ > k
    return (np.sum(kstats >= k) + 1) / (kstats.size + 1)


def _likelihood_k(theta: float, V: np.ndarray, E: np.ndarray, y: np.ndarray) -> float:
    """Estimate theta by maximizing the likelihood."""
    # weight variances by theta and add Error variance
    C = theta * V + E

    # get pgls mean
    try:
        cholesky(C)
        IC = np.linalg.inv(C)
    except (ToytreeError, ValueError, np.linalg.LinAlgError):
        return np.inf
    n = y.size
    a = np.sum(IC @ y) / np.sum(IC)

    # slogdet is more stable than det for large/small values; when sign>0,
    # Note: log(det(C)) == logdet from slogdet.
    sign, logdet = np.linalg.slogdet(C)
    logdet2 = logdet / 2.0 if sign > 0 else np.nan  # np.log(1e-12)

    # compute log likelihood
    term = y - a
    logL = -term.T @ IC @ term / 2.0 - n * np.log(2 * np.pi) / 2.0 - logdet2
    return -logL


if __name__ == "__main__":
    import toytree

    toytree.set_log_level("DEBUG")

    # generate test data
    tree = toytree.rtree.unittree(ntips=50, treeheight=1.0, seed=123)
    trait = tree.pcm.simulate_continuous_trait(
        "bm", params=1.0, seed=123, tips_only=True
    )
    error = np.random.default_rng(seed=123).uniform(0, 0.01, tree.ntips)

    # write data
    tree.write("/tmp/test.nwk")
    trait.to_csv("/tmp/test.csv")

    #
    k = phylogenetic_signal_k(tree=tree, data=trait, nsims=1000)
    print(k)

    k = phylogenetic_signal_k(tree=tree, data=trait, error=error, nsims=1000)
    print(k)

    #
    k = phylogenetic_signal_k(tree=tree, data=error, nsims=1000)
    print(k)

    k = phylogenetic_signal_k(tree=tree, data=error, error=error, nsims=1000)
    print(k)
