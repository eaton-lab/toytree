"""Adjusted Gaussian phylogenetic ANOVA and null-model bootstrap tests."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import numpy as np
import pandas as pd
from patsy import ModelDesc
from scipy.linalg import cholesky
from scipy.stats import f

from toytree.core import ToyTree
from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._inference_utils import validate_design
from toytree.pcm.src.phylolinalg.pgls import (
    PCMPGLSPruningModel,
    PCMPGLSResult,
    _build_design,
    _coerce_tip_dataframe,
    _prepare_pgls_inputs,
)
from toytree.pcm.src.sim._utils import get_rng, validate_positive_int
from toytree.pcm.src.vcv import get_vcv_matrix_from_tree
from toytree.utils import ToytreeError

__all__ = ["pgls_anova", "PCMPGLSAnovaResult"]


@dataclass
class PCMPGLSAnovaResult:
    """An ANOVA table and the models and bootstrap evidence supporting it.

    Attributes
    ----------
    table : pandas.DataFrame
        Tests indexed by term, or ``comparison`` for an explicit reduced model.
        ``df`` is the difference in design ranks; ``df_resid`` is the full-model
        residual degrees of freedom. ``statistic`` is F for ``method='f'`` and
        the ML likelihood ratio for ``method='bootstrap'``. P-values are raw,
        without multiple-testing adjustment. Failed bootstrap tests have NaN
        p-values and an explicit status.
    full_fit : PCMPGLSResult
        Observed full-model PGLS fit on the common retained tips.
    reduced_fits : dict[str, PCMPGLSResult]
        Observed null fits, keyed like the test table.
    null_statistics : pandas.DataFrame
        One row per requested bootstrap replicate; failed statistics are NaN.
        Empty for analytic tests. The observed statistic is not a replicate.
    diagnostics : pandas.DataFrame
        Per-test covariance estimates, attempted/completed/failed replicate
        counts, approximate Monte Carlo SE, and fitting messages. Null process
        variance is explicitly the ML estimate used for bootstrap generation.
    retained_tips, dropped_tips : tuple[str, ...]
        Observation identities after common formula-based row filtering.
    bootstrap_failures : pandas.DataFrame
        Test, replicate, and message for every failed bootstrap attempt.
    formula, reduced_formula : str or None
        Entered full and optional reduced formulas. Automatic term comparisons
        remove complete Patsy term blocks from the common full design.

    Notes
    -----
    Bootstrap calibration conditions on the fitted null distribution, supplied
    predictors, phylogeny, and known measurement errors. It is not guaranteed
    finite-sample exactness. No ancestral or parameter-confidence intervals
    are returned. Inspect failures and Monte Carlo precision before interpreting
    significance. Existing PGLS standard errors remain conditional summaries.
    """

    table: pd.DataFrame
    full_fit: PCMPGLSResult
    reduced_fits: dict[str, PCMPGLSResult]
    null_statistics: pd.DataFrame
    diagnostics: pd.DataFrame
    retained_tips: tuple[str, ...]
    dropped_tips: tuple[str, ...]
    bootstrap_failures: pd.DataFrame
    formula: str
    reduced_formula: str | None

    def __repr__(self):
        return (
            f"PCMPGLSAnovaResult (nobs={len(self.retained_tips)})\n"
            f"{self.table}\n\n{self.diagnostics}"
        )

    def _repr_html_(self):
        return (
            f"<div><strong>PCMPGLSAnovaResult</strong> (nobs={len(self.retained_tips)})"
            + self.table.to_html(border=0)
            + "</div><div>Diagnostics"
            + self.diagnostics.to_html(border=0)
            + "</div>"
        )


def _require_fit(fit):
    """Reject failed optimization or invalid uncertainty before inference."""
    if (
        not fit.converged
        or not np.isfinite(fit.log_likelihood)
        or not np.isfinite(fit.params).all()
        or not np.isfinite(fit.bse).all()
    ):
        raise ToytreeError(f"PGLS fit failed: {fit.optimizer_message}")
    scale = max(
        np.linalg.norm(fit.fittedvalues + fit.resid),
        np.linalg.norm(fit.fittedvalues),
        np.finfo(float).tiny,
    )
    if np.linalg.norm(fit.resid) <= np.finfo(float).eps * fit.nobs * scale:
        raise ToytreeError("No residual variation remains for ANOVA inference.")
    return fit


def _likelihood_ratio(full, reduced):
    """Accept only roundoff-sized negative differences between nested ML fits."""
    value = 2.0 * (full.log_likelihood - reduced.log_likelihood)
    tolerance = 1e-8 * max(1.0, abs(full.log_likelihood), abs(reduced.log_likelihood))
    if not np.isfinite(value) or value < -tolerance:
        raise ToytreeError(
            "Full-model likelihood is below its nested null; optimization failed."
        )
    return max(0.0, value)


def _comparison_candidate(model, fit, candidate):
    """Use a competing model's lambda as an additional valid search candidate.

    Comparing nested models gives useful starts that the scalar profile grid
    may miss. Both objectives are evaluated, never the LR statistic clipped.
    """
    if candidate == fit.lambda_:
        return fit
    try:
        alternative = _require_fit(model.fit(candidate))
    except (ToytreeError, np.linalg.LinAlgError, ValueError):
        return fit
    if alternative.log_likelihood > fit.log_likelihood:
        alternative.lambda_optimized = True
        alternative.optimizer_message = (
            fit.optimizer_message + " Improved at a comparison-model lambda candidate."
        )
        return alternative
    return fit


def _fit_models(full_model, reduced_models, lambda_):
    """Fit common-data models, checking comparison-derived lambda candidates."""
    full = _require_fit(full_model.fit(lambda_))
    reduced = {
        term: _require_fit(model.fit(lambda_)) for term, model in reduced_models.items()
    }
    if lambda_ is None:
        for fit in reduced.values():
            full = _comparison_candidate(full_model, full, fit.lambda_)
        for term, model in reduced_models.items():
            reduced[term] = _comparison_candidate(model, reduced[term], full.lambda_)
    return full, reduced


def _fit_pair(full_model, reduced_model, values, lambda_):
    """Refit both models to one bootstrap response without rebuilding designs."""
    full_model._y = np.asarray(values, dtype=float)
    reduced_model._y = np.asarray(values, dtype=float)
    full, reduced = _fit_models(full_model, {"null": reduced_model}, lambda_)
    return _likelihood_ratio(full, reduced["null"])


def _prepare_comparisons(tree, formula, data, reduced_formula, y_stderr, epsilon):
    """Build all designs on a single normalized tree and shared observation set."""
    if reduced_formula is not None:
        if not isinstance(reduced_formula, str) or "~" not in reduced_formula:
            raise ToytreeError(
                "reduced_formula must be a full response ~ predictors formula."
            )
        if (
            not isinstance(formula, str)
            or formula.split("~")[0].strip() != reduced_formula.split("~")[0].strip()
        ):
            raise ToytreeError("Full and reduced formulas must have the same response.")
        tip_data = _coerce_tip_dataframe(tree, data)
        yf, _ = _build_design(formula, tip_data)
        yr, _ = _build_design(reduced_formula, tip_data)
        keep = yf.index.intersection(yr.index)
        # Keep the original tree identities available to shared input validation;
        # Patsy will drop these rows in every subsequent model preparation.
        tip_data.loc[~tip_data.index.isin(keep), :] = np.nan
        data = tip_data
    fit_tree, ymat, xmat, errors = _prepare_pgls_inputs(
        tree,
        formula,
        data,
        y_stderr,
        epsilon,
    )
    validate_design(xmat.to_numpy(), ymat.iloc[:, 0].to_numpy())
    if reduced_formula is None:
        description = ModelDesc.from_formula(formula)
        if any(len(term.factors) > 1 for term in description.rhs_termlist):
            raise ToytreeError("Interaction tests require an explicit reduced_formula.")
        slices = xmat.design_info.term_name_slices
        if "Intercept" not in slices:
            raise ToytreeError(
                "Automatic term tables require an intercept; supply reduced_formula."
            )
        reduced = {
            term: xmat.drop(columns=xmat.columns[block])
            for term, block in slices.items()
            if term != "Intercept"
        }
        if not reduced:
            raise ToytreeError("The model has no non-intercept terms to test.")
    else:
        retained = _coerce_tip_dataframe(tree, data).loc[ymat.index]
        yr, xr = _build_design(reduced_formula, retained)
        if not yr.index.equals(ymat.index) or not np.allclose(
            yr.iloc[:, 0], ymat.iloc[:, 0]
        ):
            raise ToytreeError(
                "Compared models must use the same response and retained observations."
            )
        reduced = {"comparison": xr}
    for xr in reduced.values():
        validate_design(xr.to_numpy(), ymat.iloc[:, 0].to_numpy())
        if xr.shape[1] >= xmat.shape[1]:
            raise ToytreeError(
                "Reduced model must have fewer coefficients than the full model."
            )
        residual = (
            xr.to_numpy() - xmat.to_numpy() @ np.linalg.lstsq(xmat, xr, rcond=None)[0]
        )
        if np.linalg.norm(residual) > 1e-9 * max(1.0, np.linalg.norm(xr)):
            raise ToytreeError(
                "Reduced design must be nested in the full design's column space."
            )
    return fit_tree, ymat, xmat, errors, reduced


@add_subpackage_method(PhyloCompAPI)
def pgls_anova(
    tree: ToyTree,
    formula: str,
    data: pd.DataFrame | None = None,
    *,
    reduced_formula: str | None = None,
    method: str = "auto",
    lambda_: float | None = None,
    y_stderr: str | Mapping | pd.Series | None = None,
    nsims: int = 999,
    seed=None,
    epsilon: float = 1e-12,
) -> PCMPGLSAnovaResult:
    """Test Gaussian phylogenetic regression terms or nested model hypotheses.

    Parameters
    ----------
    tree : ToyTree
        Rooted tree with finite nonnegative branches and positive root height.
        A working copy is normalized to root height one, as in ``pgls``.
    formula : str
        Patsy formula for a continuous response, e.g. ``y ~ C(group) + x``.
        With no reduced formula, each non-intercept term is tested after
        accounting for the others. These adjusted tests are Type II-equivalent
        for additive models; automatic tables require an intercept and reject
        interactions. Categorical predictors are allowed, categorical responses
        are not. Terms need not be categorical.
    data : pandas.DataFrame or None
        Data aligned by unique tip names or numeric node indices. None uses
        stored tree features. Patsy drops missing formula rows; both models use
        their common retained observations. Duplicate identities, nonfinite
        designs, absent/aliased levels, and insufficient residual df are errors.
    reduced_formula : str or None
        Explicit nested null formula with the same response expression. Tests
        all additional full-model dimensions jointly, including interactions.
        At least one coefficient is required in each full-rank design.
    method : {'auto', 'f', 'bootstrap'}
        Auto uses the exact Gaussian F reference only for explicitly fixed
        lambda and zero measurement error; otherwise uses a parametric null
        bootstrap. Explicit f rejects estimated covariance shape. Bootstrap
        uses the ML likelihood ratio, not an F or chi-square reference.
    lambda_ : float or None
        Fixed Pagel covariance lambda, or None to estimate it separately in
        each observed and bootstrap fit. It is not a smoothing penalty. Exact
        F calibration assumes this fixed covariance shape is correctly specified.
    y_stderr : str, Mapping, pandas.Series, or None
        Known response standard errors, in response units, aligned as in pgls.
        Missing SEs mean zero. Their squared values enter absolute diagonal
        error covariance; nonzero errors require bootstrap calibration.
    nsims : int, default=999
        Positive number of bootstrap datasets, excluding the observed response.
        Unused by analytic tests. Runtime scales with replicates and term count.
    seed : int, numpy.random.SeedSequence, numpy.random.Generator, or None
        Simulation RNG contract: integers restart reproducible streams; supplied
        Generators are consumed in place. Unused by analytic tests. Booleans and
        negative integer seeds are invalid. Each test gets an independent stream.
    epsilon : float, default=1e-12
        Positive numerical floor for zero paths on the normalized working tree.
        This is an explicit approximation, not a repair for negative branches.

    Returns
    -------
    PCMPGLSAnovaResult
        Test table, observed fits, null statistics, retained/dropped identities,
        and convergence/Monte Carlo diagnostics. P-values are unadjusted. Any
        failed required bootstrap replicate makes that test's p-value missing;
        attempts are not silently discarded or replaced.

    Notes
    -----
    Bootstrap responses have the fitted null mean and covariance
    ``sigma2_ML * V_lambda + diag(SE**2)``; predictors and supplied errors stay
    fixed. Covariance parameters are refitted in every replicate, following the
    requested lambda policy. The p-value is (exceedances + 1)/(nsims + 1), with
    ties included. This is estimated-null calibration, not guaranteed exact
    finite-sample inference or Garland's OLS-based simulation ANOVA. Ordinary
    PGLS fits retain their existing residual-df variance reporting; the bootstrap
    generator uses the ML variance instead. Dense tip covariance is built once
    for bootstrap generation; fitting uses the existing PGLS engine. Ancestor
    uncertainty, post-hoc comparisons, PGLM tests, and RRPP are not provided.

    Raises
    ------
    ToytreeError
        Invalid models, controls, covariance, identities, or failed observed
        fits. Bootstrap fit failures are instead retained in the result.

    Examples
    --------
    >>> result = tree.pcm.pgls_anova("size ~ C(habitat)", data=data, lambda_=1.0)
    >>> result.table
    >>> result = tree.pcm.pgls_anova(
    ...     "size ~ C(habitat) * x", data=data,
    ...     reduced_formula="size ~ C(habitat) + x", seed=123)
    """
    if method not in {"auto", "f", "bootstrap"}:
        raise ToytreeError("method must be 'auto', 'f', or 'bootstrap'.")
    fit_tree, ymat, xmat, errors, designs = _prepare_comparisons(
        tree,
        formula,
        data,
        reduced_formula,
        y_stderr,
        epsilon,
    )
    analytic = lambda_ is not None and not np.any(errors)
    if method == "auto":
        method = "f" if analytic else "bootstrap"
    if method == "f" and not analytic:
        raise ToytreeError(
            "F calibration requires fixed lambda and zero measurement error; "
            "use bootstrap."
        )
    if method == "bootstrap":
        nsims = validate_positive_int(nsims, "nsims")
        rng = get_rng(seed)
        # Stable term order makes additive formula ordering irrelevant to draws.
        streams = {
            term: np.random.default_rng(int(rng.integers(0, 2**63)))
            for term in sorted(designs)
        }
    else:
        nsims = 0

    def model(design):
        return PCMPGLSPruningModel(
            fit_tree, ymat, design, y_obs_var=errors, epsilon=epsilon
        )

    full_model = model(xmat)
    reduced_models = {term: model(xr) for term, xr in designs.items()}
    full_fit, reduced_fits = _fit_models(full_model, reduced_models, lambda_)
    rows, diagnostics, failures = [], [], []
    nulls = pd.DataFrame(
        np.nan,
        index=pd.RangeIndex(1, nsims + 1, name="replicate"),
        columns=list(designs),
    )
    covariance = get_vcv_matrix_from_tree(fit_tree) if nsims else None
    for term, xr in designs.items():
        reduced_model = reduced_models[term]
        reduced_fit = reduced_fits[term]
        df, residual_df = xmat.shape[1] - xr.shape[1], len(ymat) - xmat.shape[1]
        stats_r = reduced_model._profile_stats(reduced_fit.lambda_)
        sigma_ml = (
            stats_r.rss / len(ymat)
            if stats_r.process_variance is None
            else stats_r.process_variance
        )
        n_failed, mc_se = 0, np.nan
        if method == "f":
            stats_f = full_model._profile_stats(full_fit.lambda_)
            difference = stats_r.rss - stats_f.rss
            if difference < -1e-8 * max(1.0, stats_r.rss):
                raise ToytreeError(
                    "Negative nested residual difference; check numerical conditioning."
                )
            statistic = (max(0.0, difference) / df) / (stats_f.rss / residual_df)
            pvalue = f.sf(statistic, df, residual_df)
        else:
            statistic = _likelihood_ratio(full_fit, reduced_fit)
            v = covariance * reduced_fit.lambda_
            np.fill_diagonal(v, np.diag(covariance))
            cov = sigma_ml * v + np.diag(errors)
            try:
                factor = cholesky(cov, lower=True)
            except np.linalg.LinAlgError as exc:
                raise ToytreeError(
                    "Singular fitted null covariance cannot generate "
                    "bootstrap responses."
                ) from exc
            # Separate mutable models keep observed fit objects and stats intact.
            boot_full, boot_reduced = model(xmat), model(xr)
            for replicate in nulls.index:
                values = reduced_fit.fittedvalues.to_numpy() + factor @ streams[
                    term
                ].normal(size=len(ymat))
                try:
                    nulls.loc[replicate, term] = _fit_pair(
                        boot_full, boot_reduced, values, lambda_
                    )
                except (
                    ToytreeError,
                    np.linalg.LinAlgError,
                    ValueError,
                    FloatingPointError,
                ) as exc:
                    n_failed += 1
                    failures.append(
                        {"test": term, "replicate": replicate, "message": str(exc)}
                    )
            if n_failed:
                pvalue = np.nan
            else:
                exceedances = int((nulls[term] >= statistic).sum())
                pvalue = (exceedances + 1) / (nsims + 1)
                mc_se = np.sqrt(pvalue * (1 - pvalue) / (nsims + 1))
        status = "bootstrap_failed" if n_failed else "ok"
        rows.append(
            dict(
                test=term,
                df=df,
                df_resid=residual_df,
                statistic=statistic,
                pvalue=pvalue,
                method=method,
                status=status,
            )
        )
        diagnostics.append(
            dict(
                test=term,
                nobs=len(ymat),
                lambda_full=full_fit.lambda_,
                lambda_null=reduced_fit.lambda_,
                sigma2_null_ml=sigma_ml,
                nsims=nsims,
                completed=nsims - n_failed,
                failed=n_failed,
                mc_se=mc_se,
                full_message=full_fit.optimizer_message,
                null_message=reduced_fit.optimizer_message,
            )
        )
    kept = tuple(ymat.index)
    return PCMPGLSAnovaResult(
        pd.DataFrame(rows).set_index("test"),
        full_fit,
        reduced_fits,
        nulls,
        pd.DataFrame(diagnostics).set_index("test"),
        kept,
        tuple(t for t in tree.get_tip_labels() if t not in kept),
        pd.DataFrame(failures, columns=["test", "replicate", "message"]),
        formula,
        reduced_formula,
    )
