"""Numerical reversible DNA models in A, C, G, T order."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.linalg import eigh

from toytree.infer.src.distance.sequence_distance import _frequency_option
from toytree.utils import ToytreeError

__all__ = ["NucleotideModel"]


def _positive_vector(value, size, name):
    """Validate finite, strictly positive model parameters without coercion."""
    try:
        raw = np.asarray(value)
        if raw.dtype.kind not in "iuf" or raw.shape != (size,):
            raise ValueError
        values = np.array(raw, dtype=float, copy=True)
    except (ValueError, TypeError, OverflowError) as exc:
        raise ToytreeError(f"{name} requires {size} positive real values.") from exc
    if not np.isfinite(values).all() or (values <= 0).any():
        raise ToytreeError(f"{name} requires finite, strictly positive values.")
    return values


class NucleotideModel:
    """Define a fixed DNA substitution model for simulation and likelihood.

    A model describes relative substitution rates and stationary base
    frequencies. It does not estimate parameters from an alignment. Branch
    lengths measure expected substitutions per site, rather than elapsed time.

    Parameters
    ----------
    model : {"JC69", "K80", "F81", "HKY85", "TN93", "GTR"}, default="JC69"
        Stationary, reversible nucleotide model. JC69 uses equal base frequencies
        and exchangeabilities; K80 adds transition bias. F81 allows unequal base
        frequencies, HKY85 adds a shared transition bias, TN93 allows separate
        A-G and C-T biases, and GTR allows six distinct exchangeabilities.
    base_frequencies : array-like or mapping or None, default=None
        Four strictly positive proportions in A, C, G, T order, or a mapping
        with exactly those four keys. Required for F81, HKY85, TN93, and GTR.
        Values must sum to one within absolute tolerance 1e-12; accepted rounding
        noise is normalized. JC69 and K80 fix frequencies at 0.25 and reject
        this argument. Frequencies are not estimated automatically here.
    kappa : float or array-like or None, default=None
        Positive transition exchangeability relative to transversions. K80 and
        HKY85 accept one scalar, default 2. TN93 accepts two values in A-G, C-T
        order, default (2, 2). This is not the observed transition/transversion
        count ratio. Other models reject kappa.
    exchangeabilities : array-like or None, default=None
        Six strictly positive GTR exchangeabilities in AC, AG, AT, CG, CT, GT
        order. Required for GTR and rejected by other models. Their common scale
        is arbitrary: multiplying all six by the same factor leaves the
        normalized model unchanged.

    Attributes
    ----------
    name : str
        Model family name.
    base_frequencies : numpy.ndarray
        Independent copy of the four stationary probabilities, shape (4,).
    exchangeabilities : numpy.ndarray
        Independent copy of the six supplied or model-defined relative rates,
        shape (6,), in AC, AG, AT, CG, CT, GT order.
    q_matrix : numpy.ndarray
        Independent copy of the rate matrix, shape (4, 4), in A, C, G, T order.
        Rows sum to zero and the stationary mean substitution rate is one.

    Raises
    ------
    ToytreeError
        If parameters are missing, unused by the chosen family, nonpositive,
        nonfinite, incorrectly shaped, or numerically degenerate.

    Notes
    -----
    Transition probabilities are computed as exp(Q * distance). Rows represent
    starting bases and columns represent ending bases. Site-rate variation is
    supplied separately through SiteRateMixture. Returned arrays can be edited
    without changing this model. Parameter fitting is performed by methods such
    as fit_sequence_tree with explicit fit_parameters, not by this constructor.

    Examples
    --------
    Construct the homogeneous JC69 default or a transition-biased HKY85 model.

    >>> import toytree
    >>> import numpy as np
    >>> jc = toytree.infer.NucleotideModel()
    >>> jc.name
    'JC69'
    >>> hky = toytree.infer.NucleotideModel(
    ...     "HKY85", base_frequencies={"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3},
    ...     kappa=3.0,
    ... )
    >>> bool(np.allclose(hky.transition_matrix(0.1).sum(axis=1), 1.0))
    True

    Supply both transition biases for TN93, or all six GTR exchangeabilities.

    >>> tn93 = toytree.infer.NucleotideModel(
    ...     "TN93", base_frequencies=[0.3, 0.2, 0.2, 0.3], kappa=(2.0, 4.0),
    ... )
    >>> gtr = toytree.infer.NucleotideModel(
    ...     "GTR", base_frequencies=[0.3, 0.2, 0.2, 0.3],
    ...     exchangeabilities=[1.0, 3.0, 1.0, 1.0, 2.0, 1.0],
    ... )

    Use the same model to generate an alignment and evaluate its likelihood.

    >>> tree = toytree.tree("((a:0.1,b:0.1):0.1,c:0.2,d:0.2);")
    >>> alignment = tree.pcm.simulate_sequence_alignment(100, model=hky, seed=123)
    >>> alignment.shape
    (4, 100)
    >>> score = toytree.infer.sequence_tree_loglikelihood(tree, alignment, model=hky)
    >>> bool(np.isfinite(score))
    True
    """

    def __init__(
        self,
        model: Literal["JC69", "K80", "F81", "HKY85", "TN93", "GTR"] = "JC69",
        *,
        base_frequencies: ArrayLike | Mapping[str, float] | None = None,
        kappa: ArrayLike | None = None,
        exchangeabilities: ArrayLike | None = None,
    ) -> None:
        """Initialize the fixed model from supplied substitution parameters."""
        if model not in ("JC69", "K80", "F81", "HKY85", "TN93", "GTR"):
            raise ToytreeError("Unknown nucleotide model.")
        self._name = model
        if model in ("JC69", "K80"):
            if base_frequencies is not None:
                raise ToytreeError(f"{model} fixes base frequencies at one quarter.")
            pi = np.full(4, 0.25)
        else:
            source, pi = _frequency_option(base_frequencies, "F81")
            if source != "supplied" or (pi <= 0).any():
                raise ToytreeError(
                    "NucleotideModel requires supplied positive frequencies."
                )
        rates = np.ones(6)
        if model in ("K80", "HKY85"):
            val = 2.0 if kappa is None else kappa
            rates[[1, 4]] = _positive_vector([val], 1, "kappa")[0]
        elif model == "TN93":
            rates[[1, 4]] = _positive_vector(
                (2.0, 2.0) if kappa is None else kappa, 2, "kappa"
            )
        elif kappa is not None:
            raise ToytreeError(f"kappa is not used by {model}.")
        if model == "GTR":
            rates = _positive_vector(exchangeabilities, 6, "exchangeabilities")
        elif exchangeabilities is not None:
            raise ToytreeError("exchangeabilities applies only to GTR.")
        # Scaling all exchangeabilities leaves the normalized model unchanged.
        relative = rates / rates.max()
        if (relative <= 0).any():
            raise ToytreeError("Exchangeability ratios exceed numerical precision.")
        symmetric = np.zeros((4, 4))
        symmetric[np.triu_indices(4, 1)] = relative
        symmetric += symmetric.T
        q = symmetric * pi[None, :]
        np.fill_diagonal(q, -q.sum(axis=1))
        mean = -pi @ np.diag(q)
        if not np.isfinite(mean) or mean <= 0:
            raise ToytreeError("Numerically degenerate nucleotide model.")
        q /= mean
        rootpi = np.sqrt(pi)
        symq = rootpi[:, None] * q / rootpi[None, :]
        if not np.isfinite(symq).all():
            raise ToytreeError("Numerically degenerate nucleotide model.")
        eigenvalues, eigenvectors = eigh(symq)
        # Exactly one stationary mode; do not accept effective reducibility.
        if eigenvalues[-2] >= -1e-12 or abs(eigenvalues[-1]) > 1e-10:
            raise ToytreeError("Numerically degenerate nucleotide model.")
        eigenvalues[-1] = 0
        self._pi, self._rates, self._q = pi, rates, q
        self._eigenvalues, self._eigenvectors = eigenvalues, eigenvectors

    @property
    def name(self) -> str:
        """Return the model name."""
        return self._name

    @property
    def base_frequencies(self) -> NDArray[np.float64]:
        """Return independent stationary probabilities in A,C,G,T order."""
        return self._pi.copy()

    @property
    def exchangeabilities(self) -> NDArray[np.float64]:
        """Return independent relative rates in AC,AG,AT,CG,CT,GT order."""
        return self._rates.copy()

    @property
    def q_matrix(self) -> NDArray[np.float64]:
        """Return an independent mean-rate-normalized generator matrix."""
        return self._q.copy()

    def transition_matrix(self, distance: float) -> NDArray[np.float64]:
        """Return the probabilities of base changes along a branch.

        Parameters
        ----------
        distance : float
            Finite nonnegative length in expected substitutions per site at
            stationarity. Zero returns the identity matrix.

        Returns
        -------
        numpy.ndarray
            A new (4, 4) stochastic matrix in A, C, G, T order. Entry [i, j] is
            the probability of ending in base j given starting base i; each row
            sums to one. The returned array does not share model storage.

        Raises
        ------
        ToytreeError
            If distance is invalid or probabilities lose numerical precision.

        Examples
        --------
        >>> model = NucleotideModel()
        >>> bool(np.array_equal(model.transition_matrix(0.0), np.eye(4)))
        True
        >>> bool(np.allclose(model.transition_matrix(0.2).sum(axis=1), 1.0))
        True
        """
        if (
            isinstance(distance, (bool, np.bool_))
            or not isinstance(distance, (int, float, np.integer, np.floating))
            or not np.isfinite(distance)
            or distance < 0
        ):
            raise ToytreeError("distance must be finite and nonnegative.")
        if distance == 0:
            return np.eye(4)
        with np.errstate(over="ignore"):
            short = distance * abs(self._eigenvalues[0]) <= 0.1
            argument = self._eigenvalues * distance
            decay = np.expm1(argument) if short else np.exp(argument)
        symp = (self._eigenvectors * decay) @ self._eigenvectors.T
        p = symp * np.sqrt(self._pi[None, :] / self._pi[:, None])
        if short:
            p += np.eye(4)
        if p.min() < -1e-10 or not np.allclose(p.sum(axis=1), 1, atol=1e-10):
            raise ToytreeError("Transition probabilities lost numerical precision.")
        # Remove only floating-point noise from a mathematically stochastic P.
        p = np.maximum(p, 0)
        return p / p.sum(axis=1)[:, None]
