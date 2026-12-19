from dataclasses import dataclass
from typing import Literal, Optional

import numpy as np
import pandas as pd

__all__ = ["PCMModelResult", "aic_table"]


@dataclass
class PCMModelResult:
    """Minimal fit-result protocol for PCM model comparison.

    Parameters
    ----------
    model : str
        Model name shown in the comparison table.
    log_likelihood : float
        Maximized model log-likelihood.
    nparams : int
        Number of estimated model parameters.
    """

    model: str
    log_likelihood: float
    nparams: int


def aic_table(
    models: list[PCMModelResult],
    nobs: Optional[int] = None,
    rank_by: Literal["AIC", "AICc"] = "AIC",
):
    """Compare fitted models using AIC and, when sample size is known, AICc.

    Parameters
    ----------
    models : list[PCMModelResult]
        Nonempty collection of fitted results with ``model``,
        ``log_likelihood``, and ``nparams``. Compare likelihoods for the same
        observations under compatible likelihood and root conventions.
        Optional ``converged`` flags determine eligibility for model weights.
    nobs : int or None, default=None
        Positive sample size used for the AICc correction. An explicit value
        overrides stored counts. Otherwise, infer it when every result has the
        same positive integer ``nobs``. Missing, None, or zero stored counts
        leave AICc unavailable; conflicting positive counts raise ValueError.
        For discrete CTMC fits, the stored count includes nonmissing tip and
        internal observations. It is not an estimated effective sample size.
    rank_by : {"AIC", "AICc"}, default="AIC"
        Criterion used to sort rows and define the generic ``weight`` and
        ``evidence_ratio_vs_best`` columns. Ranking by AICc requires an explicit
        or inferred sample size. Inferring nobs does not change the default
        ranking criterion.

    Returns
    -------
    pandas.DataFrame
        Model names, log likelihoods, parameter counts, convergence, AIC,
        differences from the best eligible AIC, weights and evidence ratios.
        When nobs is available, also includes nobs, AICc, AICc_defined, and
        corresponding comparison columns. AICc is infinity and AICc_defined
        is False when ``nobs <= nparams + 1``. Failed or nonfinite fits remain
        in the table but receive zero weight when eligible alternatives exist;
        if none exist, the criterion's weights are NaN.

    Raises
    ------
    ValueError
        If models is empty, rank_by is invalid, known stored counts disagree,
        AICc ranking lacks a sample size, or a parameter count is invalid.
    ToytreeError
        If an explicit or nonzero stored sample size is not a positive integer.

    Notes
    -----
    Matching observation counts is necessary but does not establish that two
    fits used the same observations. An explicit nobs can express a different
    sample-size convention; it does not make incompatible datasets comparable.
    The correction is ``2 * k * (k + 1) / (nobs - k - 1)``. Its use with
    phylogenetically dependent observations requires the chosen nobs convention
    to be interpreted alongside the model assumptions.
    """
    from toytree.pcm.src._shared.validation import validate_positive_int

    if rank_by not in {"AIC", "AICc"}:
        raise ValueError("rank_by must be 'AIC' or 'AICc'.")
    models = list(models)
    if not models:
        raise ValueError("models must contain at least one fitted result.")
    if nobs is not None:
        nobs = validate_positive_int(nobs, "nobs")
    else:
        # Older result objects may lack counts or use zero as an unspecified
        # default. Do not silently borrow a count from only some of the fits.
        counts = []
        for model in models:
            count = getattr(model, "nobs", None)
            if (
                isinstance(count, (int, np.integer))
                and not isinstance(count, (bool, np.bool_))
                and count == 0
            ):
                count = None
            if count is not None:
                count = validate_positive_int(count, "model.nobs")
            counts.append(count)
        known_counts = {count for count in counts if count is not None}
        if len(known_counts) > 1:
            raise ValueError(
                "Models have different stored nobs values. Compare fits to "
                "the same observations; an explicit nobs should only override "
                "the sample-size convention."
            )
        if None not in counts:
            nobs = counts[0]
    if rank_by == "AICc" and nobs is None:
        raise ValueError(
            "rank_by='AICc' requires nobs, either explicitly or as a "
            "matching positive count stored on every fitted result."
        )
    rows = []
    for m in models:
        k = m.nparams
        if (
            isinstance(k, (bool, np.bool_))
            or not isinstance(k, (int, np.integer))
            or k < 0
        ):
            raise ValueError("nparams must be a non-negative integer.")
        ll = float(m.log_likelihood)
        converged = bool(getattr(m, "converged", True))
        rows.append((m.model, ll, k, 2 * k - 2 * ll, converged))
    df = pd.DataFrame(rows, columns=["model", "loglik", "k", "AIC", "converged"])
    if nobs is not None:
        df["nobs"] = nobs
        den = nobs - df["k"] - 1
        df["AICc_defined"] = den > 0
        df["AICc"] = np.inf
        valid = den > 0
        df.loc[valid, "AICc"] = df.loc[valid, "AIC"] + (
            2 * df.loc[valid, "k"] * (df.loc[valid, "k"] + 1) / den[valid]
        )
    for criterion in ["AIC", "AICc"] if nobs is not None else ["AIC"]:
        valid = df["converged"] & np.isfinite(df[criterion]) & np.isfinite(df["loglik"])
        df[f"d{criterion}"] = np.nan
        df[f"weight_{criterion}"] = 0.0
        df[f"evidence_ratio_vs_best_{criterion}"] = np.nan
        if valid.any():
            delta = df.loc[valid, criterion] - df.loc[valid, criterion].min()
            weights = np.exp(-0.5 * delta)
            weights /= weights.sum()
            df.loc[valid, f"d{criterion}"] = delta
            df.loc[valid, f"weight_{criterion}"] = weights
            df.loc[valid, f"evidence_ratio_vs_best_{criterion}"] = (
                weights.max() / weights
            )
        else:
            df[f"weight_{criterion}"] = np.nan
    df["weight"] = df[f"weight_{rank_by}"]
    df["evidence_ratio_vs_best"] = df[f"evidence_ratio_vs_best_{rank_by}"]
    df["rank_by"] = rank_by
    return df.sort_values(["converged", rank_by], ascending=[False, True]).reset_index(
        drop=True
    )
