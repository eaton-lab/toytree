"""Observed-predictor step regression with whole-search null bootstrap.

This is distinct from a discrete-character latent-liability threshold model.
The initial contract has fixed predictors, complete responses, and no sampling
error. Inference is a plug-in parametric bootstrap, not a chi-square test.
"""

import ast
from dataclasses import dataclass, field, replace

import numpy as np
import pandas as pd
from patsy import ModelDesc
from scipy.linalg import solve_triangular

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import tip_dataframe, validate_design
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.pcm.src.regression._pgls_gaussian import (
    covariance_kernel,
    lambda_settings,
    prepare_regression,
)
from toytree.pcm.src.regression.pgls_multivariate import _fit
from toytree.utils import ToytreeError

__all__ = ["pgls_threshold", "PCMThresholdPGLSResult", "PCMThresholdBootstrapResult"]


def _partitions(values, minimum):
    """Enumerate [lower, upper) intervals; tied values never separate."""
    unique = np.unique(values)
    records = []
    for lower, upper in zip(unique[:-1], unique[1:]):
        nlow = int(np.count_nonzero(values <= lower))
        if min(nlow, len(values) - nlow) < minimum:
            continue
        # Avoid overflow and rounding onto the excluded upper endpoint.
        midpoint = lower / 2 + upper / 2
        if not lower <= midpoint < upper:
            midpoint = lower
        records.append(
            dict(
                lower=float(lower),
                upper=float(upper),
                cutoff=float(midpoint),
                n_low=nlow,
                n_high=len(values) - nlow,
            )
        )
    if not records:
        raise ToytreeError("No distinct predictor partitions meet min_group_size.")
    return pd.DataFrame(records).rename_axis("partition")


def _augment(data, column, name):
    """Build a checked model on the same observations and tree kernel."""
    x = np.column_stack((data.x, column))
    validate_design(x, data.y)
    if len(x) - x.shape[1] < data.y.shape[1]:
        raise ToytreeError("Residual degrees of freedom must be at least q.")
    return replace(data, x=x, columns=(*data.columns, name))


def _search(data, values, partitions, settings):
    """Refit continuous and all step designs, preserving every failed fit."""
    linear_data = _augment(data, values, "continuous")
    linear = _fit(linear_data, **settings)
    records, fits = [], {}
    for idx, row in partitions.iterrows():
        record = dict(
            partition=idx,
            **row.to_dict(),
            success=False,
            log_likelihood=np.nan,
            lambda_=np.nan,
            lambda_boundary=False,
            message="",
        )
        try:
            step_data = _augment(data, (values > row.lower).astype(float), "step")
            fit = _fit(step_data, **settings)
            fits[idx] = fit
            record.update(
                success=bool(fit["converged"]),
                log_likelihood=fit["log_likelihood"],
                lambda_=fit["lambda_"],
                lambda_boundary=bool(
                    settings["fixed"] is None
                    and any(
                        np.isclose(fit["lambda_"], v, atol=1e-6, rtol=0)
                        for v in settings["bounds"]
                    )
                ),
                message=fit["message"],
            )
        except (ToytreeError, ValueError, np.linalg.LinAlgError) as exc:
            record["message"] = str(exc)
        records.append(record)
    profile = pd.DataFrame(records).set_index("partition")
    profile[["n_low", "n_high"]] = profile[["n_low", "n_high"]].astype(int)
    if not fits:
        profile["loglik_loss"] = np.nan
        return linear, fits, None, profile, False
    # Deterministic tie break: the first (lowest) partition in increasing order.
    best = max(fits, key=lambda idx: fits[idx]["log_likelihood"])
    profile["loglik_loss"] = fits[best]["log_likelihood"] - profile.log_likelihood
    complete = bool(linear["converged"] and profile.success.all())
    return linear, fits, best, profile, complete


def _clade_cover(tree, high):
    """Maximal pure descendant clades, a descriptive cover, not transitions."""
    states = {}
    for node in tree.traverse("postorder"):
        states[node.idx] = (
            {bool(high[node.idx])}
            if node.is_leaf()
            else set.union(*(states[c.idx] for c in node.children))
        )
    covers = {False: [], True: []}
    for node in tree:
        state = states[node.idx]
        if len(state) == 1 and (node.up is None or len(states[node.up.idx]) > 1):
            covers[next(iter(state))].append(node.idx)
    return covers


@dataclass
class PCMThresholdBootstrapResult:
    """Whole-search plug-in bootstrap; p-value withheld after any failure.

    ``partitions`` retains every candidate likelihood/failure in each replicate.
    ``mcse`` describes simulation error, not error from estimating the null model.
    """

    statistic: float
    pvalue: float | None
    mcse: float | None
    complete: bool
    replicates: pd.DataFrame = field(repr=False)
    partitions: pd.DataFrame = field(repr=False)
    method: str = "parametric bootstrap under continuous PGLS; entire search refitted"

    @property
    def mc_interval(self):
        """Exact 95% binomial interval for the bootstrap tail probability.

        This quantifies Monte Carlo uncertainty conditional on the fitted null,
        not uncertainty in a biological parameter. Unlike the plug-in MCSE it
        remains informative when none or all of the simulated statistics exceed
        the observed statistic. The reported p-value retains its plus-one rule.
        Incomplete searches withhold this interval as well as the p-value.
        """
        from scipy.stats import binomtest

        if not self.complete or not len(self.replicates):
            return None
        exceedances = int((self.replicates.statistic >= self.statistic).sum())
        interval = binomtest(exceedances, len(self.replicates)).proportion_ci(
            confidence_level=0.95, method="exact"
        )
        return float(interval.low), float(interval.high)


@dataclass
class PCMThresholdPGLSResult:
    """Enumerated step fits and continuous comparator on identical observations.

    ``params`` and ``sigma`` describe the selected step fit. They are selected
    estimates; ordinary fixed-cutoff confidence intervals would ignore selection
    and are deliberately not provided. ``threshold_interval`` is [lower, upper),
    an equivalence interval for the observed partition, NOT a confidence interval.
    ``near_ties`` uses descriptive log-likelihood loss <= 2, not a confidence set.
    """

    predictor: str
    params: pd.DataFrame
    linear_params: pd.DataFrame
    sigma: pd.DataFrame
    fittedvalues: pd.DataFrame
    linear_fittedvalues: pd.DataFrame
    groups: pd.Series
    profile: pd.DataFrame = field(repr=False)
    model_comparison: pd.DataFrame
    best_partition: int
    threshold_interval: tuple
    cutoff: float
    statistic: float
    complete: bool
    retained_tips: tuple
    diagnostics: dict = field(repr=False)
    optimizer_records: pd.DataFrame = field(repr=False)
    _data: object = field(repr=False)
    _values: np.ndarray = field(repr=False)
    _partitions: pd.DataFrame = field(repr=False)
    _settings: dict = field(repr=False)
    _linear: dict = field(repr=False)
    _statistic: float = field(repr=False)

    def __repr__(self):
        """Show the selected partition without printing every observation."""
        return (
            f"PCMThresholdPGLSResult(nobs={len(self.retained_tips)}, "
            f"responses={len(self.params.columns)}, "
            f"threshold_interval={self.threshold_interval}, "
            f"statistic={self.statistic:.4g}, complete={self.complete})"
        )

    def compare_linear(self, nrep=999, seed=None):
        """Test whether the best step improves on a continuous association.

        For every replicate simulate responses under the fitted continuous model
        conditional on the observed predictor, nuisance design, and tree. Refit
        the continuous model and EVERY admissible step partition, including each
        model's free lambda and residual covariance. The statistic may be negative
        because these models are nonnested. Report (1 + count(delta* >= delta)) /
        (nrep + 1). No chi-square reference, clipping at zero, or fixed-cutoff test
        is used. No TF search or predictor uncertainty is calibrated here.

        All nrep records are retained. If any fit/search fails, ``complete=False``
        and pvalue/mcse are None; failed replicates are never silently discarded.
        Input and null estimates are snapshotted independently of display tables.
        With only two distinct predictor levels the two shapes are identical;
        fitting is descriptive and this comparison raises an identification error.
        """
        nrep = validate_positive_int(nrep, "nrep")
        if not self.complete:
            raise ToytreeError(
                "Bootstrap requires a complete observed search and converged fits."
            )
        if np.unique(self._values).size == 2:
            raise ToytreeError(
                "Two predictor levels give identical continuous and step models; "
                "their shape cannot be compared."
            )
        rng = get_rng(seed)
        linear = self._linear
        c = covariance_kernel(self._data.kernel, linear["lambda_"])
        factor_c = np.linalg.cholesky(c)
        factor_s = np.linalg.cholesky(linear["sigma"])
        x = np.column_stack((self._data.x, self._values))
        center = x @ linear["beta"]
        records, profiles = [], []
        for idx in range(nrep):
            y = center + factor_c @ rng.normal(size=center.shape) @ factor_s.T
            record = dict(
                replicate=idx,
                success=False,
                statistic=np.nan,
                best_partition=None,
                linear_lambda=np.nan,
                step_lambda=np.nan,
                candidates_attempted=0,
                candidates_succeeded=0,
                error="",
            )
            try:
                null, fits, best, profile, complete = _search(
                    replace(self._data, y=y),
                    self._values,
                    self._partitions,
                    self._settings,
                )
                profiles.append(profile.reset_index().assign(replicate=idx))
                record.update(
                    candidates_attempted=len(profile),
                    candidates_succeeded=int(profile.success.sum()),
                )
                if best is None:
                    raise ToytreeError(
                        "Every threshold candidate failed; inspect partitions."
                    )
                record.update(
                    success=complete,
                    statistic=2
                    * (fits[best]["log_likelihood"] - null["log_likelihood"]),
                    best_partition=best,
                    linear_lambda=null["lambda_"],
                    step_lambda=fits[best]["lambda_"],
                    candidates_attempted=len(profile),
                    candidates_succeeded=int(profile.success.sum()),
                    error=""
                    if complete
                    else "One or more model fits failed; inspect partitions.",
                )
            except (ToytreeError, ValueError, np.linalg.LinAlgError) as exc:
                record["error"] = str(exc)
            records.append(record)
        frame = pd.DataFrame(records)
        complete = bool(frame.success.all())
        # Recompute the observed statistic from the immutable numerical snapshot.
        observed = self._statistic
        pvalue = (
            (1 + np.count_nonzero(frame.statistic >= observed)) / (nrep + 1)
            if complete
            else None
        )
        mcse = float(np.sqrt(pvalue * (1 - pvalue) / nrep)) if complete else None
        return PCMThresholdBootstrapResult(
            observed,
            pvalue,
            mcse,
            complete,
            frame,
            pd.concat(profiles, ignore_index=True) if profiles else pd.DataFrame(),
        )


def _prepare_fixed_predictor(
    tree, responses, predictor, formula, data, lambda_, lambda_bounds, max_iter
):
    """Shared validation without fitting a step model or imposing its size rule."""
    fixed, bounds = lambda_settings(lambda_, lambda_bounds)
    max_iter = validate_positive_int(max_iter, "max_iter")
    prepared = prepare_regression(tree, responses, formula, data)
    prepared = replace(
        prepared,
        x=prepared.x.copy(),
        y=prepared.y.copy(),
        kernel=prepared.kernel.copy(),
    )
    frame = tip_dataframe(tree, data)
    if not isinstance(predictor, str) or predictor not in frame:
        raise ToytreeError("predictor must name a data column.")
    if predictor in prepared.responses:
        raise ToytreeError("predictor must differ from the responses.")
    series = frame[predictor]
    if (
        not pd.api.types.is_numeric_dtype(series)
        or pd.api.types.is_bool_dtype(series)
        or np.iscomplexobj(series)
    ):
        raise ToytreeError("predictor must contain continuous real numeric values.")
    values = series.to_numpy(dtype=float, copy=True)
    if not np.isfinite(values).all():
        raise ToytreeError("predictor must be finite at every tip.")
    # Inspect Patsy expressions, including Q('names with spaces'), without eval.
    for term in ModelDesc.from_formula(formula).rhs_termlist:
        for factor in term.factors:
            nodes = ast.walk(ast.parse(factor.code, mode="eval"))
            if any(
                (isinstance(n, ast.Name) and n.id == predictor)
                or (isinstance(n, ast.Constant) and n.value == predictor)
                for n in nodes
            ):
                raise ToytreeError(
                    "formula must exclude the predictor and its transformations."
                )
    if "Intercept" not in prepared.columns:
        raise ToytreeError("formula must include an intercept.")
    if {"continuous", "step"} & set(prepared.columns):
        raise ToytreeError("Nuisance columns 'continuous' and 'step' are reserved.")
    settings = dict(fixed=fixed, bounds=bounds, max_iter=max_iter, nstarts=1)
    return prepared, values, settings


@add_subpackage_method(PhyloCompAPI)
def pgls_threshold(
    tree,
    responses,
    predictor,
    formula="~1",
    data=None,
    *,
    min_group_size=5,
    cutoffs="shared",
    lambda_=None,
    lambda_bounds=(0.0, 1.0),
    max_iter=1000,
):
    """Compare an observed-predictor step with continuous multivariate PGLS.

    Parameters
    ----------
    tree : ToyTree
        Rooted tree; BM covariance is divided by its original maximum depth.
    responses : str or sequence of str
        Complete continuous numeric response columns. One shared step cutoff
        and covariance lambda, with separate coefficients for each response.
    predictor : str
        Complete finite numeric column treated as fixed (no measurement error).
    formula : str
        RHS-only nuisance design including an intercept, e.g. '~stage'. Exclude
        the predictor and transformations/interactions of it. The comparator
        appends its continuous value; each alternative appends I(t > tau).
    data : pandas.DataFrame or None
        Exactly one labeled row per tip, or data from tree features. No dropping.
    cutoffs : str
        "shared" (default), or "response_specific" for two jointly fitted responses.
        Separate cutoffs return PCMCurvePGLSResult.
    min_group_size : int
        At least 5 observations per side (default 5). Set before searching.
    lambda_ : float or None
        Fixed residual Pagel lambda or independently profiled in every fit.
    lambda_bounds : pair
        Explicit support within [0, 1]. Covariance endpoints are evaluated.
    max_iter : int
        Maximum iterations per local covariance optimization.

    Notes
    -----
    Fits use Gaussian ML with Cov(E) = C_lambda kron Sigma, with no observation
    error. All distinct predictor partitions meeting the size rule are attempted.
    Ties stay together. A rank-deficient or failed candidate makes the search
    incomplete and prevents inference rather than silently shrinking the search.
    Formula aliases that encode the predictor cannot be detected automatically.

    The nuisance-only fit is returned as descriptive context. ``compare_linear``
    tests step versus continuous shape, not the omnibus absence of association.
    Apparent grouping by one clade does not establish repeated evolutionary shifts.
    A step can approximate a sigmoid: support does not establish a discontinuity,
    molecular bistability, causal direction, or reciprocal jump signs.
    """
    if cutoffs not in ("shared", "response_specific"):
        raise ToytreeError("cutoffs must be shared or response_specific.")
    minimum = validate_positive_int(min_group_size, "min_group_size")
    if minimum < 5:
        raise ToytreeError("min_group_size must be at least 5.")
    prepared, values, settings = _prepare_fixed_predictor(
        tree, responses, predictor, formula, data, lambda_, lambda_bounds, max_iter
    )
    partitions = _partitions(values, minimum)
    if cutoffs == "response_specific":
        if len(prepared.responses) != 2:
            raise ToytreeError("Separate cutoffs currently require two responses.")
        from .pgls_curve import _make_result

        return _make_result(
            prepared, values, partitions, settings, dict(shape="step", cutoffs=cutoffs)
        )
    linear, fits, best, profile, complete = _search(
        prepared, values, partitions, settings
    )
    if best is None:
        raise ToytreeError(
            f"Every threshold candidate failed: {profile.message.to_dict()}"
        )
    nuisance = _fit(prepared, **settings)
    complete = complete and nuisance["converged"]
    chosen = fits[best]
    selected = partitions.loc[best]
    high = values > selected.lower
    x = np.column_stack((prepared.x, high.astype(float)))
    linear_x = np.column_stack((prepared.x, values))
    cover_records = []
    for idx, row in partitions.iterrows():
        cover = _clade_cover(tree, values > row.lower)
        cover_records.append(
            dict(
                partition=idx,
                low_clades=tuple(cover[False]),
                high_clades=tuple(cover[True]),
                one_clade_separation=min(map(len, cover.values())) == 1,
            )
        )
    profile = profile.join(pd.DataFrame(cover_records).set_index("partition"))
    covariance = covariance_kernel(prepared.kernel, chosen["lambda_"])
    wx = solve_triangular(np.linalg.cholesky(covariance), x, lower=True)
    qmatrix, _ = np.linalg.qr(wx, mode="reduced")
    leverage = (qmatrix**2).sum(axis=1)
    statistic = 2 * (chosen["log_likelihood"] - linear["log_likelihood"])
    model_records = []
    for name, fit, p in [
        ("nuisance", nuisance, prepared.x.shape[1]),
        ("continuous", linear, x.shape[1]),
        ("step", chosen, x.shape[1]),
    ]:
        model_records.append(
            dict(
                model=name,
                log_likelihood=fit["log_likelihood"],
                lambda_=fit["lambda_"],
                converged=fit["converged"],
                coefficients_per_response=p,
            )
        )
    optimizer = []
    for name, fit in [("continuous", linear), ("nuisance", nuisance), *fits.items()]:
        optimizer.extend(dict(model=name, **record) for record in fit["records"])

    def response_frame(array):
        return pd.DataFrame(array, index=prepared.tips, columns=prepared.responses)

    return PCMThresholdPGLSResult(
        predictor=predictor,
        params=pd.DataFrame(
            chosen["beta"].copy(),
            index=(*prepared.columns, "step"),
            columns=prepared.responses,
        ),
        linear_params=pd.DataFrame(
            linear["beta"].copy(),
            index=(*prepared.columns, "continuous"),
            columns=prepared.responses,
        ),
        sigma=pd.DataFrame(
            chosen["sigma"].copy(), index=prepared.responses, columns=prepared.responses
        ),
        fittedvalues=response_frame(x @ chosen["beta"]),
        linear_fittedvalues=response_frame(linear_x @ linear["beta"]),
        groups=pd.Series(high, index=prepared.tips, name="above_threshold"),
        profile=profile,
        model_comparison=pd.DataFrame(model_records).set_index("model"),
        best_partition=int(best),
        threshold_interval=(selected.lower, selected.upper),
        cutoff=float(selected.cutoff),
        statistic=statistic,
        complete=bool(complete),
        retained_tips=prepared.tips,
        diagnostics=dict(
            observed_statistic=statistic,
            min_group_size=minimum,
            normalization_height=prepared.height,
            lambda_bounds=settings["bounds"],
            lambda_optimized=settings["fixed"] is None,
            near_ties=tuple(profile.index[profile.loglik_loss <= 2]),
            failed_candidates=tuple(profile.index[~profile.success]),
            one_clade_separation=bool(profile.loc[best, "one_clade_separation"]),
            whitened_leverage=pd.Series(leverage, index=prepared.tips),
            leverage_note=(
                "Diagonal of hat matrix in tip-order Cholesky-whitened "
                "coordinates; not raw-tip influence."
            ),
            covariance_condition=float(np.linalg.cond(covariance)),
            interval_convention="lower <= tau < upper; group is predictor > tau",
        ),
        optimizer_records=pd.DataFrame(optimizer),
        _data=prepared,
        _values=values,
        _partitions=partitions.copy(),
        _settings=settings,
        _linear=linear,
        _statistic=statistic,
    )
