"""Pairwise DNA likelihoods with fixed reversible model parameters."""

import warnings

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import (
    _SETS,
    _SYMBOLS,
    _alignment,
    _empirical,
    _frequency_option,
)
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.infer.src.models.site_rates import _validate_mixture
from toytree.utils import ToytreeError

__all__ = ["sequence_distance_matrix_ml"]

_INDICATORS = np.array([[float(b in bases) for b in "ACGT"] for bases in _SETS])


def _pair_likelihood(model, a, b, rate_mixture=None):
    """Compress unordered symbol pairs and return a stable mean-loglikelihood."""
    mixture = _validate_mixture(rate_mixture)
    # Reversible joint probabilities make these unordered pairs equivalent.
    first, second = np.minimum(a, b).astype(np.int64), np.maximum(a, b).astype(np.int64)
    patterns, counts = np.unique(first * len(_SYMBOLS) + second, return_counts=True)
    left, right = patterns // len(_SYMBOLS), patterns % len(_SYMBOLS)
    projected = (_INDICATORS * np.sqrt(model._pi)) @ model._eigenvectors
    coefficients = projected[left] * projected[right]
    initial = (_INDICATORS[left] * _INDICATORS[right]) @ model._pi
    stationary = (_INDICATORS[left] @ model._pi) * (_INDICATORS[right] @ model._pi)
    weights = counts / counts.sum()

    def component(scaled):
        if not np.isfinite(scaled):
            raise ToytreeError("Rate-scaled distance exceeds numerical precision.")
        # expm1 preserves tiny positive mismatch probabilities near zero.
        if scaled < 0.01:
            return initial + coefficients @ np.expm1(model._eigenvalues * scaled)
        return stationary + coefficients[:, :-1] @ np.exp(
            model._eigenvalues[:-1] * scaled
        )

    def objective(distance):
        if mixture.rates == (1.0,):
            probabilities = component(distance)
        else:
            probabilities = np.zeros(len(counts))
            for rate, probability in zip(mixture.rates, mixture.weights):
                # Marginalize probabilities, never average log scores.
                probabilities += probability * component(distance * rate)
        if (probabilities <= 0).any() or not np.isfinite(probabilities).all():
            return np.inf
        return float(-weights @ np.log(probabilities))

    return objective


def _fit_pair(objective, max_distance):
    """Search all bracketed grid minima and distinguish flat/upper boundaries."""
    grid = np.r_[0.0, np.geomspace(min(1e-9, max_distance / 1e6), max_distance, 97)]
    values = np.array([objective(x) for x in grid])
    nfev = len(grid)
    finite = values[np.isfinite(values)]
    if not len(finite):
        return np.nan, "nonfinite_likelihood", np.nan, nfev, np.nan
    if np.isfinite(values).all() and np.ptp(values) <= 1e-10:
        return np.nan, "flat_likelihood", -values[0], nfev, np.nan
    candidates = [(values[0], 0.0), (values[-1], max_distance)]
    for i in range(1, len(grid) - 1):
        if values[i] <= values[i - 1] and values[i] <= values[i + 1]:
            # Do not repeatedly optimize the asymptotic numerical plateau.
            if values[i] == values[i - 1] == values[i + 1]:
                continue
            fit = minimize_scalar(
                objective,
                bounds=(grid[i - 1], grid[i + 1]),
                method="bounded",
                options={"xatol": 1e-12, "maxiter": 300},
            )
            nfev += fit.nfev
            if not fit.success or not np.isfinite(fit.fun):
                return np.nan, "optimizer_failure", np.nan, nfev, np.nan
            candidates.append((float(fit.fun), float(fit.x)))
    value, distance = min(candidates)
    # An indistinguishable likelihood at the upper limit is not a finite estimate.
    if values[-1] <= value + 1e-10:
        return np.nan, "upper_boundary", -value, nfev, distance
    status = "zero_distance" if distance == 0 else "converged"
    # Check a finite local perturbation independently of the optimizer flag.
    delta = max(1e-7, distance * 1e-5)
    neighbors = [
        objective(max(0.0, distance - delta)),
        objective(min(max_distance, distance + delta)),
    ]
    nfev += 2
    if min(neighbors) < value - 1e-10:
        return np.nan, "optimizer_failure", -value, nfev, distance
    return distance, status, -value, nfev, distance


def sequence_distance_matrix_ml(
    alignment,
    *,
    model="JC69",
    base_frequencies=None,
    kappa=None,
    exchangeabilities=None,
    deletion="pairwise",
    ambiguity="likelihood",
    rate_mixture=None,
    max_distance=10.0,
    on_invalid="raise",
    full=False,
):
    """Estimate pairwise distances by likelihood, holding model parameters fixed.

    Alignment types and label rules match sequence_distance_matrix. Supports
    JC69, K80, F81, HKY85, TN93 and GTR. Only distance is optimized. The other
    parameters follow NucleotideModel: kappa is an exchangeability ratio,
    not a transition/transversion count ratio. For unequal-composition models,
    base_frequencies=None pools usable alignment observations; 'pairwise' pools
    both rows at comparable sites; a supplied A/C/G/T vector or mapping fixes
    them explicitly. Empirical partial bases use uniform fractional counts to
    estimate composition; this plug-in estimate is not an ML frequency fit.
    All four frequencies must be positive. Supplied invalid models always raise.

    ambiguity='likelihood' sums pi[i]*P[i,j] over IUPAC-compatible states.
    These are indicator likelihoods, not fractional expected mismatch counts.
    'missing' excludes partial codes. N, ?, -, . are always excluded from each
    pair because they provide no distance information with fixed parameters.
    Complete deletion first excludes columns unusable in any row. Diagonals
    remain zero even when off-diagonal estimates are undefined.

    rate_mixture optionally supplies fixed SiteRateMixture categories. Pair
    probabilities are averaged across categories before taking log likelihoods.
    Categories have weighted mean rate one, and rates/weights are not fitted.
    Full results also include the immutable rate_mixture used.

    Distances lie in [0, max_distance], in expected substitutions/site. The
    upper search limit defaults to 10 (allowed range 1e-8 to 1e6). Flat likelihoods and
    optima indistinguishable from that limit are invalid, not clipped estimates.
    on_invalid='nan' records failures and warns once; the default raises.
    A log-spaced bracket scan plus bounded local optimization checks multiple
    candidate minima but is not a general mathematical proof of global optimality.

    Return a labeled DataFrame, or with full=True a dictionary containing
    distances, n_sites, n_ambiguous_sites, per-pair base_frequencies,
    frequency_source, model, exchangeabilities, deletion, ambiguity,
    max_distance, invalid_pairs, and pair_diagnostics. Diagnostics include
    status, converged, log_likelihood, candidate_distance and n_evaluations.
    A zero-distance optimum is valid. A flat likelihood is unidentifiable;
    a near-flat likelihood may yield an unstable estimate without being flat.
    No confidence intervals or model-parameter optimization are provided.
    """
    rate_mixture = _validate_mixture(rate_mixture)
    if ambiguity not in ("missing", "likelihood"):
        raise ToytreeError("ML ambiguity must be 'missing' or 'likelihood'.")
    if deletion not in ("pairwise", "complete"):
        raise ToytreeError("deletion must be 'pairwise' or 'complete'.")
    if on_invalid not in ("raise", "nan"):
        raise ToytreeError("on_invalid must be 'raise' or 'nan'.")
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    if (
        isinstance(max_distance, (bool, np.bool_))
        or not isinstance(max_distance, (int, float, np.integer, np.floating))
        or not np.isfinite(max_distance)
        or max_distance < 1e-8
        or max_distance > 1e6
    ):
        raise ToytreeError("max_distance must be finite and between 1e-8 and 1e6.")
    equal = model in ("JC69", "K80")
    if equal:
        if base_frequencies is not None:
            raise ToytreeError(f"{model} fixes base frequencies at one quarter.")
        source, supplied = "fixed", np.full(4, 0.25)
    else:
        source, supplied = _frequency_option(base_frequencies, "F81")
    # Validate all model options before pairwise data-dependent failures.
    model_options = dict(
        model=model,
        base_frequencies=None
        if equal
        else (supplied if supplied is not None else np.full(4, 0.25)),
        kappa=kappa,
        exchangeabilities=exchangeabilities,
    )
    # Array repr truncates precision; cache exact bytes for numerical options.
    key = repr(
        {
            name: (value.dtype.str, value.shape, value.tobytes())
            if isinstance(value, np.ndarray)
            else value
            for name, value in model_options.items()
        }
    )
    if isinstance(alignment, PreparedAlignment) and key in alignment.templates:
        template = alignment.templates[key]
    else:
        template = NucleotideModel(**model_options)
        if isinstance(alignment, PreparedAlignment):
            alignment.templates[key] = template
    codes, labels = _alignment(
        alignment, "fractional" if ambiguity == "likelihood" else "missing"
    )
    if deletion == "complete":
        policy = "fractional" if ambiguity == "likelihood" else "missing"
        mask = (
            alignment.complete_mask(policy)
            if isinstance(alignment, PreparedAlignment)
            else np.all(codes >= 0, axis=0)
        )
        codes = codes[:, mask]
    common = supplied if supplied is not None else _empirical(codes)
    common_model = None
    n = len(labels)
    distances = np.zeros((n, n))
    counts, partials = np.zeros((n, n), dtype=int), np.zeros((n, n), dtype=int)
    rows, invalid, frequencies = [], [], []
    for i in range(n):
        counts[i, i] = np.count_nonzero(codes[i] >= 0)
        partials[i, i] = np.count_nonzero(codes[i] >= 4)
        for j in range(i + 1, n):
            valid = (codes[i] >= 0) & (codes[j] >= 0)
            a, b = codes[i, valid], codes[j, valid]
            total = len(a)
            counts[i, j] = counts[j, i] = total
            partials[i, j] = partials[j, i] = np.count_nonzero((a >= 4) | (b >= 4))
            pi = _empirical(np.r_[a, b]) if source == "pairwise" else common
            frequencies.append((labels[i], labels[j], *pi))
            value, candidate, loglike, nfev = np.nan, np.nan, np.nan, 0
            status = "no_comparable_sites" if not total else None
            if status is None and (not np.isfinite(pi).all() or (pi <= 0).any()):
                status = "invalid_base_frequencies"
            if status is None:
                try:
                    current = (
                        template
                        if equal or supplied is not None
                        else common_model
                        if common_model is not None
                        else NucleotideModel(
                            model,
                            base_frequencies=pi,
                            kappa=kappa,
                            exchangeabilities=exchangeabilities,
                        )
                    )
                    if source == "alignment":
                        common_model = current
                except ToytreeError:
                    status = "degenerate_model"
                else:
                    value, status, average, nfev, candidate = _fit_pair(
                        _pair_likelihood(current, a, b, rate_mixture),
                        float(max_distance),
                    )
                    loglike = average * total
            converged = status in ("zero_distance", "converged")
            if not converged:
                invalid.append((labels[i], labels[j], status))
            rows.append(
                (labels[i], labels[j], status, converged, loglike, candidate, nfev)
            )
            distances[i, j] = distances[j, i] = value
    if invalid:
        message = (
            f"{len(invalid)} invalid likelihood-distance pair(s); first: {invalid[0]}."
        )
        if on_invalid == "raise":
            raise ToytreeError(message)
        warnings.warn(message, UserWarning, stacklevel=2)
    frame = pd.DataFrame(distances, index=labels, columns=labels)
    if not full:
        return frame
    return dict(
        distances=frame,
        n_sites=pd.DataFrame(counts, index=labels, columns=labels),
        n_ambiguous_sites=pd.DataFrame(partials, index=labels, columns=labels),
        base_frequencies=pd.DataFrame(
            frequencies, columns=["taxon1", "taxon2", "A", "C", "G", "T"]
        ),
        frequency_source=source,
        model=model,
        rate_mixture=rate_mixture,
        exchangeabilities=template.exchangeabilities,
        deletion=deletion,
        ambiguity=ambiguity,
        max_distance=float(max_distance),
        invalid_pairs=pd.DataFrame(invalid, columns=["taxon1", "taxon2", "reason"]),
        pair_diagnostics=pd.DataFrame(
            rows,
            columns=[
                "taxon1",
                "taxon2",
                "status",
                "converged",
                "log_likelihood",
                "candidate_distance",
                "n_evaluations",
            ],
        ),
    )
