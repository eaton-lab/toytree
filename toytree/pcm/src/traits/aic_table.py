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
    """Return model-comparison table with AIC and optional AICc.

    Parameters
    ----------
    models: list[PCMModelResult]
        Fitted model result objects with `model`, `log_likelihood`, and `nparams`.
    nobs: int | None
        Number of observations. If provided, AICc columns are computed.
    rank_by: Literal["AIC", "AICc"]
        Criterion used to sort rows and define generic `weight` and
        `evidence_ratio_vs_best` columns.
    """
    from toytree.pcm.src.sim._utils import validate_positive_int

    if rank_by not in {"AIC", "AICc"}:
        raise ValueError("rank_by must be 'AIC' or 'AICc'.")
    if rank_by == "AICc" and nobs is None:
        raise ValueError("rank_by='AICc' requires nobs.")
    if nobs is not None:
        nobs = validate_positive_int(nobs, "nobs")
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
