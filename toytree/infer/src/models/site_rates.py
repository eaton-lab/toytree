"""Fixed, mean-one mixtures of evolutionary rates across alignment sites."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike
from scipy.special import gammainc, gammaincc, gammaincinv

from toytree.utils import ToytreeError

__all__ = ["SiteRateMixture"]


@dataclass(frozen=True, init=False)
class SiteRateMixture:
    """Define relative evolutionary rates across alignment sites.

    A site draws one rate category that applies across every branch of its
    tree. Categories describe faster and slower sites, not different clades.
    The object is immutable and shared by simulation and likelihood methods.

    Parameters
    ----------
    rates : array-like
        Nonempty vector of finite, nonnegative relative rates. At least one
        rate must be positive. Rates are rescaled to a weighted mean of one,
        so branch lengths retain units of expected substitutions per site
        averaged across categories. A zero-rate category represents invariant
        sites, which never undergo substitutions.
    weights : array-like or None, default=None
        Category probabilities in the same order and shape as rates. None uses
        equal probabilities. Supplied values must be finite, strictly positive,
        and sum to one within absolute tolerance 1e-12. These are probabilities,
        not arbitrary counts or weights to be normalized automatically.

    Attributes
    ----------
    rates : tuple of float
        Mean-one relative rates in the supplied category order.
    weights : tuple of float
        Category probabilities in the supplied order.
    alpha : float or None
        Gamma shape when constructed with discrete_gamma; None for an explicitly
        supplied mixture. Use discrete_gamma rather than passing alpha to this
        constructor.

    Raises
    ------
    ToytreeError
        If rates or probabilities violate these requirements, have incompatible
        shapes, or cannot be normalized without losing numerical precision.

    Notes
    -----
    Simulation draws categories independently across sites. Likelihood methods
    treat categories as unobserved and sum their weighted likelihoods for each
    site before taking the logarithm. Rates and weights are fixed by default;
    selected fitting methods can estimate gamma shape with fit_alpha=True.
    The object does not infer category assignments or free-category rates.

    Examples
    --------
    Define slow and fast sites with equal probabilities; inspect normalization.

    >>> import toytree
    >>> mixture = toytree.infer.SiteRateMixture([1.0, 3.0])
    >>> mixture.rates
    (0.5, 1.5)
    >>> mixture.weights
    (0.5, 0.5)
    >>> invariant = toytree.infer.SiteRateMixture([0.0, 2.0], weights=[0.2, 0.8])
    >>> invariant.rates
    (0.0, 1.25)

    Build four discrete-gamma categories and use them with a substitution model.

    >>> gamma = toytree.infer.SiteRateMixture.discrete_gamma(alpha=0.7, ncategories=4)
    >>> gamma.weights
    (0.25, 0.25, 0.25, 0.25)
    >>> round(sum(r * w for r, w in zip(gamma.rates, gamma.weights)), 12)
    1.0
    >>> model = toytree.infer.NucleotideModel()
    >>> tree = toytree.tree("((a:0.1,b:0.1):0.1,c:0.2,d:0.2);")
    >>> alignment = tree.pcm.simulate_sequence_alignment(
    ...     100, model=model, rate_mixture=gamma, seed=123,
    ... )
    >>> score = toytree.infer.sequence_tree_loglikelihood(
    ...     tree, alignment, model=model, rate_mixture=gamma,
    ... )
    >>> bool(np.isfinite(score))
    True
    """

    rates: tuple[float, ...]
    weights: tuple[float, ...]
    alpha: float | None = None

    def __init__(self, rates: ArrayLike, weights: ArrayLike | None = None) -> None:
        """Normalize supplied site rates while preserving category probabilities."""
        try:
            raw = np.asarray(rates)
            if raw.ndim != 1 or not raw.size or raw.dtype.kind not in "iuf":
                raise ValueError
            values = np.array(raw, dtype=float, copy=True)
            raw_weights = (
                np.asarray(weights)
                if weights is not None
                else np.full(len(values), 1 / len(values))
            )
            if raw_weights.shape != values.shape or raw_weights.dtype.kind not in "iuf":
                raise ValueError
            probabilities = np.array(raw_weights, dtype=float, copy=True)
        except (ValueError, TypeError, OverflowError) as exc:
            raise ToytreeError(
                "Rates and weights require matching real vectors."
            ) from exc
        if not np.isfinite(values).all() or (values < 0).any() or not values.max() > 0:
            raise ToytreeError("Rates must be finite, nonnegative, and not all zero.")
        if (
            not np.isfinite(probabilities).all()
            or (probabilities <= 0).any()
            or not np.isclose(probabilities.sum(), 1, rtol=0, atol=1e-12)
        ):
            raise ToytreeError("Weights must be positive and sum to one.")
        probabilities /= probabilities.sum()
        # Scale before averaging to avoid overflowing valid finite inputs.
        relative = values / values.max()
        mean = relative @ probabilities
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            normalized = relative / mean
        if (
            not np.isfinite(normalized).all()
            or ((normalized == 0) & (values > 0)).any()
        ):
            raise ToytreeError("Rate ratios exceed numerical precision.")
        object.__setattr__(self, "rates", tuple(float(x) for x in normalized))
        object.__setattr__(self, "weights", tuple(float(x) for x in probabilities))

    @classmethod
    def discrete_gamma(cls, alpha: float, ncategories: int = 4) -> SiteRateMixture:
        """Approximate a mean-one gamma distribution with equal-probability bins.

        Parameters
        ----------
        alpha : float
            Finite positive gamma shape. Small values describe stronger rate
            variation; large values approach equal rates. Gamma scale is chosen
            to give mean one, so alpha does not change branch-length units.
        ncategories : int, default=4
            Positive number of equal-probability bins, fixed during fitting.
            Each rate is its bin's conditional mean, not its quantile midpoint.
            One category gives rate one and cannot identify alpha from data.

        Returns
        -------
        SiteRateMixture
            An immutable mixture with ncategories mean-one rates, equal weights,
            and the supplied shape stored in alpha. This constructs a generating
            or evaluation model; it does not estimate alpha from an alignment.

        Raises
        ------
        ToytreeError
            If alpha or ncategories is invalid, or a positive category rate
            cannot be represented numerically. No invariant bin is silently added.

        Examples
        --------
        >>> gamma = SiteRateMixture.discrete_gamma(0.5, ncategories=4)
        >>> gamma.alpha, len(gamma.rates)
        (0.5, 4)
        >>> gamma.weights
        (0.25, 0.25, 0.25, 0.25)
        >>> SiteRateMixture.discrete_gamma(0.5, ncategories=1).rates
        (1.0,)
        """
        if (
            isinstance(alpha, (bool, np.bool_))
            or not isinstance(alpha, (int, float, np.integer, np.floating))
            or not np.isfinite(alpha)
            or alpha <= 0
        ):
            raise ToytreeError("alpha must be a finite positive number.")
        if (
            isinstance(ncategories, (bool, np.bool_))
            or not isinstance(ncategories, (int, np.integer))
            or ncategories < 1
        ):
            raise ToytreeError("ncategories must be a positive integer.")
        cut = gammaincinv(alpha, np.arange(ncategories + 1) / ncategories)
        lower = gammainc(alpha + 1, cut)
        upper = gammaincc(alpha + 1, cut)
        # Choose the tail that avoids subtracting two numbers close to one.
        mass = np.where(lower[:-1] < 0.5, np.diff(lower), -np.diff(upper))
        rates = ncategories * mass
        if not np.isfinite(rates).all() or (rates <= 0).any():
            raise ToytreeError("Gamma category rates exceed numerical precision.")
        result = cls(rates)
        object.__setattr__(result, "alpha", float(alpha))
        return result


def _validate_mixture(value):
    """Resolve the unchanged homogeneous default and reject informal inputs."""
    if value is None:
        return SiteRateMixture([1])
    if not isinstance(value, SiteRateMixture):
        raise ToytreeError("rate_mixture must be a SiteRateMixture or None.")
    return value


def _scaled_lengths(lengths, rate):
    """Scale topology edges, excluding the root stem, without input mutation."""
    result = lengths.copy()
    with np.errstate(over="ignore"):
        result[:-1] *= rate
    if not np.isfinite(result[:-1]).all():
        raise ToytreeError("Rate-scaled branch lengths exceed numerical precision.")
    return result
