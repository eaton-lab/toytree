"""Multivariate Gaussian PGLS with explicit observation-error covariance.

Likelihood calculations use dense, tip-major Gaussian algebra. This module
provides an ML baseline for low-dimensional comparative regression, not a
latent-predictor or gene-network model. Conditional intervals and plug-in
bootstrap tests have different uncertainty contracts.
"""

from dataclasses import dataclass, field, replace

import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import norm, t

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.pcm.src.regression._pgls_gaussian import (
    covariance_kernel,
    dense_profile,
    lambda_settings,
    prepare_regression,
    separable_profile,
)
from toytree.utils import ToytreeError

__all__ = [
    "pgls_multivariate",
    "PCMMultivariatePGLSResult",
    "PCMPGLSJointTestResult",
]


def _fit_separable(data, fixed, bounds, max_iter):
    """Search a scalar covariance profile, retaining invalid endpoints."""
    records, candidates = [], []

    def evaluate(value, kind="profile"):
        try:
            fit = separable_profile(data.y, data.x, data.kernel, value)
            if not np.isfinite(fit["log_likelihood"]):
                raise np.linalg.LinAlgError("Nonfinite likelihood.")
            candidates.append(fit)
            records.append(
                dict(
                    kind=kind,
                    lambda_=value,
                    success=True,
                    log_likelihood=fit["log_likelihood"],
                    message="",
                )
            )
            return -fit["log_likelihood"]
        except (np.linalg.LinAlgError, ValueError) as exc:
            records.append(
                dict(
                    kind=kind,
                    lambda_=value,
                    success=False,
                    log_likelihood=np.nan,
                    message=str(exc),
                )
            )
            return np.inf

    failed_searches = 0
    if fixed is not None:
        evaluate(fixed, "fixed")
    else:
        grid = np.linspace(*bounds, 33)
        values = np.array([evaluate(value, "grid") for value in grid])
        # Profile every bracketed local minimum, including finite regions next
        # to inadmissible singular endpoints. Endpoints remain candidates.
        for idx in range(1, len(grid) - 1):
            if (
                np.isfinite(values[idx])
                and np.ptp(values[np.isfinite(values)]) > 1e-10
                and (values[idx] <= values[idx - 1] and values[idx] <= values[idx + 1])
            ):
                optimum = minimize_scalar(
                    evaluate,
                    bounds=(grid[idx - 1], grid[idx + 1]),
                    method="bounded",
                    options={"maxiter": max_iter, "xatol": 1e-9},
                )
                failed_searches += not optimum.success
                records.append(
                    dict(
                        kind="optimizer",
                        lambda_=float(optimum.x),
                        success=bool(optimum.success),
                        log_likelihood=-float(optimum.fun),
                        message=str(optimum.message),
                    )
                )
    if not candidates:
        raise ToytreeError(
            "No finite multivariate likelihood: singular tree or residual covariance."
        )
    best = max(candidates, key=lambda item: item["log_likelihood"])
    best.update(
        converged=failed_searches == 0,
        records=records,
        message=(
            "Analytic GLS/profile fit."
            if not failed_searches
            else "One or more covariance profile searches failed."
        ),
    )
    return best


def _fit_with_error(data, fixed, bounds, max_iter, nstarts):
    """Fit absolute error covariances with PSD process covariance candidates."""
    n, q = data.y.shape
    scales = np.std(data.y, axis=0)
    scales[scales == 0] = 1
    y = data.y / scales
    error = data.error / scales[None, :, None] / scales[None, None, :]
    rows, cols = np.tril_indices(q)
    diag_indices = np.flatnonzero(rows == cols)
    residual = y - data.x @ np.linalg.lstsq(data.x, y, rcond=None)[0]
    initial_cov = residual.T @ residual / n
    # A positive starting point changes only initialization, never the model.
    initial_factor = np.linalg.cholesky(initial_cov + np.eye(q) * 0.1)
    initial = initial_factor[rows, cols]
    records, candidates = [], []

    def run(lambda_fixed, start, face):
        free_lambda = lambda_fixed is None
        parameter_bounds = [(None, None)] * len(initial)
        for index in diag_indices:
            parameter_bounds[index] = (0.0, None)
        theta = start.copy()
        for index in face:
            theta[index] = 0
            parameter_bounds[index] = (0.0, 0.0)
        if free_lambda:
            theta = np.r_[theta, (bounds[0] + bounds[1]) / 2]
            parameter_bounds.append(bounds)

        def objective(parameters):
            factor = np.zeros((q, q))
            factor[rows, cols] = parameters[: len(initial)]
            lam = parameters[-1] if free_lambda else lambda_fixed
            try:
                fit, dsigma, dlam = dense_profile(
                    y,
                    data.x,
                    data.kernel,
                    error,
                    factor @ factor.T,
                    lam,
                    True,
                )
                derivative = ((dsigma + dsigma.T) @ factor)[rows, cols]
                if free_lambda:
                    derivative = np.r_[derivative, dlam]
                return -fit["log_likelihood"], derivative
            except (np.linalg.LinAlgError, ValueError):
                return np.inf, np.zeros(len(parameters))

        optimum = minimize(
            objective,
            theta,
            jac=True,
            method="L-BFGS-B",
            bounds=parameter_bounds,
            options={"maxiter": max_iter, "ftol": 1e-12, "gtol": 1e-7},
        )
        factor = np.zeros((q, q))
        factor[rows, cols] = optimum.x[: len(initial)]
        lam = float(optimum.x[-1]) if free_lambda else lambda_fixed
        record = dict(
            kind="error optimizer",
            lambda_=lam,
            face=tuple(face),
            success=bool(optimum.success),
            message=str(optimum.message),
            log_likelihood=np.nan,
        )
        try:
            fit = dense_profile(
                data.y,
                data.x,
                data.kernel,
                data.error,
                (factor @ factor.T) * scales[:, None] * scales[None, :],
                lam,
            )
            if not np.isfinite(fit["log_likelihood"]):
                raise np.linalg.LinAlgError("Nonfinite fitted likelihood.")
            record["log_likelihood"] = fit["log_likelihood"]
            fit.update(converged=bool(optimum.success), message=str(optimum.message))
            candidates.append(fit)
        except (np.linalg.LinAlgError, ValueError) as exc:
            record.update(success=False, message=str(exc))
        records.append(record)

    choices = [fixed] if fixed is not None else [None, bounds[0], bounds[1]]
    for lam in choices:
        for multiplier in np.geomspace(0.3, 3.0, nstarts):
            run(lam, initial * multiplier, ())
        # Explicit diagonal-zero faces supplement the bounded full search.
        for index in diag_indices:
            run(lam, initial, (int(index),))
        # The entire process can be absent while observation covariance is PD.
        try:
            fit = dense_profile(
                data.y,
                data.x,
                data.kernel,
                data.error,
                np.zeros((q, q)),
                fixed if fixed is not None else bounds[0],
            )
            fit.update(converged=True, message="Zero process covariance boundary.")
            candidates.append(fit)
        except (np.linalg.LinAlgError, ValueError):
            pass
    if not candidates:
        raise ToytreeError("No finite likelihood with the supplied observation errors.")
    best = max(candidates, key=lambda item: item["log_likelihood"])
    best["records"] = records
    # Very small eigenvalues in standardized observation units can indicate an
    # unbounded mixed-exact/noisy likelihood. Withhold convergence in that case.
    standardized = best["sigma"] / scales[:, None] / scales[None, :]
    total = np.kron(covariance_kernel(data.kernel, best["lambda_"]), standardized)
    total += block_diag(*error)
    eig = np.linalg.eigvalsh(total)
    if eig[0] <= 1e-10 * max(1.0, eig[-1]):
        best["converged"] = False
        best["message"] = (
            "Near-singular observation covariance; inspect identification."
        )
    return best


def _fit(data, fixed, bounds, max_iter, nstarts):
    """Dispatch according to actual, rather than merely supplied, errors."""
    if np.any(data.error):
        return _fit_with_error(data, fixed, bounds, max_iter, nstarts)
    return _fit_separable(data, fixed, bounds, max_iter)


@dataclass
class PCMPGLSJointTestResult:
    """Null-bootstrap joint test with every requested replicate retained."""

    statistic: float
    pvalue: float | None
    mcse: float | None
    columns: tuple
    replicates: pd.DataFrame = field(repr=False)
    complete: bool = False
    method: str = "plug-in parametric null bootstrap; covariance refitted"


@dataclass
class PCMMultivariatePGLSResult:
    """Labeled ML fit with separate coefficient and process covariance.

    ``sigma`` is always the ML process covariance. Without observation error,
    ``vcov`` uses the same residual-df correction as scalar PGLS. For fixed
    lambda this gives exact marginal t coverage under the Gaussian model.
    Coefficient covariance uses (predictor, response) ordering. Other intervals
    condition on fitted covariance parameters. Joint tests refit those parameters.
    """

    params: pd.DataFrame
    bse: pd.DataFrame
    vcov: pd.DataFrame
    sigma: pd.DataFrame
    fittedvalues: pd.DataFrame
    resid: pd.DataFrame
    log_likelihood: float
    lambda_: float
    lambda_optimized: bool
    lambda_bounds: tuple
    nobs: int
    df_resid: int
    nparams: int
    retained_tips: tuple
    response_names: tuple
    design_columns: tuple
    normalization_height: float
    uncertainty: str
    converged: bool
    optimizer_message: str
    diagnostics: dict = field(repr=False)
    optimizer_records: pd.DataFrame = field(repr=False)
    observation_covariances: dict = field(repr=False)
    dropped_tips: tuple = ()
    objective: str = "ML"
    _data: object = field(default=None, repr=False)
    _settings: dict = field(default_factory=dict, repr=False)

    def conf_int(self, level=0.95):
        """Return marginal coefficient intervals, not simultaneous regions."""
        if (
            isinstance(level, (bool, np.bool_))
            or not np.isfinite(level)
            or not 0 < level < 1
        ):
            raise ToytreeError("level must lie strictly between zero and one.")
        distribution = (
            t(self.df_resid) if self.uncertainty == "exact marginal t" else norm
        )
        radius = distribution.ppf((1 + level) / 2) * self.bse.to_numpy().ravel()
        center = self.params.to_numpy().ravel()
        return pd.DataFrame(
            {"lower": center - radius, "upper": center + radius},
            index=self.vcov.index,
        )

    def test_terms(self, columns, nrep=999, seed=None):
        """Test zero coefficients for named design columns across all responses.

        Simulate under the restricted ML fit and refit both models, including
        free covariance parameters. The plus-one p-value is withheld if any
        bootstrap fit fails. These are plug-in tests; calibration depends on
        model, sample size, and selection. Searching candidates requires a
        separate multiplicity correction. At least one null design column
        must remain. ``columns`` names design columns, not formula term groups.
        """
        nrep = validate_positive_int(nrep, "nrep")
        columns = (columns,) if isinstance(columns, str) else tuple(columns)
        if not columns or len(set(columns)) != len(columns):
            raise ToytreeError("columns must name unique coefficients to test.")
        if not set(columns).issubset(self.design_columns):
            raise ToytreeError("Unknown design column in joint test.")
        keep = [i for i, name in enumerate(self.design_columns) if name not in columns]
        if not keep:
            raise ToytreeError("The null model must retain at least one design column.")
        if not self.converged:
            raise ToytreeError("Joint tests require a converged observed fit.")
        null_data = replace(
            self._data,
            x=self._data.x[:, keep],
            columns=tuple(self.design_columns[i] for i in keep),
        )
        null = _fit(null_data, **self._settings)
        if not null["converged"]:
            raise ToytreeError("The observed null model did not converge.")
        statistic = 2 * (self.log_likelihood - null["log_likelihood"])
        if statistic < -1e-6:
            raise ToytreeError("Alternative likelihood is below its nested null.")
        statistic = max(0.0, statistic)
        covariance = np.kron(
            covariance_kernel(null_data.kernel, null["lambda_"]),
            null["sigma"],
        ) + block_diag(*null_data.error)
        factor = np.linalg.cholesky(covariance)
        center = (null_data.x @ null["beta"]).ravel()
        rng = get_rng(seed)
        records = []
        for idx in range(nrep):
            y = (center + factor @ rng.normal(size=center.size)).reshape(
                self._data.y.shape
            )
            try:
                fitted_null = _fit(replace(null_data, y=y), **self._settings)
                fitted_alt = _fit(replace(self._data, y=y), **self._settings)
                value = 2 * (
                    fitted_alt["log_likelihood"] - fitted_null["log_likelihood"]
                )
                if (
                    not fitted_null["converged"]
                    or not fitted_alt["converged"]
                    or value < -1e-6
                ):
                    raise ToytreeError(
                        "Nonconverged or inconsistent bootstrap likelihood."
                    )
                records.append(
                    dict(
                        replicate=idx,
                        success=True,
                        statistic=max(0.0, value),
                        error=None,
                        null_lambda=fitted_null["lambda_"],
                        alt_lambda=fitted_alt["lambda_"],
                    )
                )
            except (ToytreeError, ValueError, np.linalg.LinAlgError) as exc:
                records.append(
                    dict(
                        replicate=idx,
                        success=False,
                        statistic=np.nan,
                        error=str(exc),
                        null_lambda=np.nan,
                        alt_lambda=np.nan,
                    )
                )
        frame = pd.DataFrame(records)
        complete = bool(frame.success.all())
        pvalue = (
            (1 + np.count_nonzero(frame.statistic >= statistic)) / (nrep + 1)
            if complete
            else None
        )
        mcse = float(np.sqrt(pvalue * (1 - pvalue) / nrep)) if complete else None
        return PCMPGLSJointTestResult(statistic, pvalue, mcse, columns, frame, complete)

    def __repr__(self):
        """Summarize model dimensions without hiding its uncertainty contract."""
        return (
            f"PCMMultivariatePGLSResult(nobs={self.nobs}, "
            f"responses={len(self.response_names)}, lambda_={self.lambda_:.4g}, "
            f"converged={self.converged}, uncertainty={self.uncertainty!r})"
        )


@add_subpackage_method(PhyloCompAPI)
def pgls_multivariate(
    tree,
    responses,
    formula,
    data=None,
    *,
    lambda_=None,
    lambda_bounds=(0.0, 1.0),
    error_cov=None,
    max_iter=1000,
    nstarts=3,
):
    """Fit low-dimensional multivariate Gaussian phylogenetic regression.

    Parameters
    ----------
    tree : ToyTree
        Rooted tree with finite nonnegative edge lengths. Its BM tip covariance
        is divided by the original maximum root-to-tip depth. The tree is not
        changed; no diagonal jitter or zero-branch floor is added.
    responses : str or sequence of str
        Unique continuous response columns. All tips require finite responses.
    formula : str
        RHS-only Patsy formula, e.g. ``"~ tf_flower + stage"``. Every response
        shares this full-rank design. Missing predictors raise rather than drop.
    data : pandas.DataFrame or None
        Complete, labeled tip data, or features attached to the tree.
    lambda_ : float or None
        Fixed residual Pagel lambda, or None for ML estimation.
    lambda_bounds : pair of float
        Explicit support satisfying 0 <= lower < upper <= 1. These bounds can
        be narrower than existing scalar PGLS's admissible tree-based range.
    error_cov : mapping or None
        Exactly one q by q PSD covariance of observed population-mean error
        per tip, in absolute response units. Labeled axes align by response
        identity. A missing entry is an error; explicit zeros mean exact data.
        No predictor uncertainty is modeled. Nonzero errors require numerical
        covariance optimization; zero process-variance boundaries are allowed.
    max_iter : int
        Maximum iterations per local covariance optimization.
    nstarts : int
        Number of deterministic full-covariance starts per lambda configuration
        when observation error is present. Diagonal-zero faces and lambda
        endpoints are searched additionally, not exhaustively over all PSD faces.

    Returns
    -------
    PCMMultivariatePGLSResult
        Coefficients, ML process covariance, labeled coefficient covariance,
        residuals, optimizer records, and a joint null-bootstrap test method.
        With fixed lambda and no error, marginal intervals use exact t inference.
        Other intervals condition on the estimated covariance parameters. Small
        samples can under-cover; optimizer success is not calibrated inference.

    Notes
    -----
    The model is Y = X B + E, with tip-major Cov(E) = C_lambda kron Sigma
    plus independent-between-tip observation-error blocks. The likelihood is
    ML, not REML. No-error fitting requires residual degrees of freedom >= q
    and full-rank residual scatter. Known-error covariance can reach a PSD
    boundary; inspect rank and near-singular observation diagnostics. Dense
    error fitting requires O((n*q)^2) memory and O((n*q)^3) factorization work.
    """
    lambda_, bounds = lambda_settings(lambda_, lambda_bounds)
    max_iter = validate_positive_int(max_iter, "max_iter")
    nstarts = validate_positive_int(nstarts, "nstarts")
    prepared = prepare_regression(tree, responses, formula, data, error_cov)
    settings = dict(fixed=lambda_, bounds=bounds, max_iter=max_iter, nstarts=nstarts)
    fit = _fit(prepared, **settings)
    n, q = prepared.y.shape
    p = prepared.x.shape[1]
    exact = lambda_ is not None and not np.any(prepared.error)
    covariance = fit["vcov"] * (n / (n - p) if not np.any(prepared.error) else 1.0)
    index = pd.MultiIndex.from_product(
        [prepared.columns, prepared.responses],
        names=["predictor", "response"],
    )

    def response_frame(values):
        return pd.DataFrame(values, index=prepared.tips, columns=prepared.responses)

    total_cov = np.kron(
        covariance_kernel(prepared.kernel, fit["lambda_"]),
        fit["sigma"],
    ) + block_diag(*prepared.error)
    sig = fit["sigma"]
    sd = np.sqrt(np.maximum(np.diag(sig), 0))
    divisor = np.where(sd > 0, sd, 1)
    rank = int(np.linalg.matrix_rank(sig / divisor[:, None] / divisor[None, :]))
    return PCMMultivariatePGLSResult(
        params=pd.DataFrame(
            fit["beta"], index=prepared.columns, columns=prepared.responses
        ),
        bse=pd.DataFrame(
            np.sqrt(np.diag(covariance)).reshape(p, q),
            index=prepared.columns,
            columns=prepared.responses,
        ),
        vcov=pd.DataFrame(covariance, index=index, columns=index),
        sigma=pd.DataFrame(sig, index=prepared.responses, columns=prepared.responses),
        fittedvalues=response_frame(prepared.x @ fit["beta"]),
        resid=response_frame(prepared.y - prepared.x @ fit["beta"]),
        log_likelihood=fit["log_likelihood"],
        lambda_=fit["lambda_"],
        lambda_optimized=lambda_ is None,
        lambda_bounds=bounds,
        nobs=n,
        df_resid=n - p,
        nparams=p * q + q * (q + 1) // 2 + (lambda_ is None),
        retained_tips=prepared.tips,
        response_names=prepared.responses,
        design_columns=prepared.columns,
        normalization_height=prepared.height,
        uncertainty="exact marginal t" if exact else "conditional normal approximation",
        converged=fit["converged"],
        optimizer_message=fit["message"],
        diagnostics=dict(
            process_rank=rank,
            process_boundary=rank < q,
            lambda_boundary=bool(
                lambda_ is None
                and any(
                    np.isclose(fit["lambda_"], endpoint, atol=1e-6, rtol=0)
                    for endpoint in bounds
                )
            ),
            covariance_condition=float(np.linalg.cond(total_cov)),
            lambda_structurally_active=bool(
                np.any(sig)
                and np.any(prepared.kernel - np.diag(np.diag(prepared.kernel)))
            ),
            coefficient_order="predictor-major",
            observation_order="tip-major",
        ),
        optimizer_records=pd.DataFrame(fit["records"]),
        observation_covariances={
            name: pd.DataFrame(
                block, index=prepared.responses, columns=prepared.responses
            )
            for name, block in zip(prepared.tips, prepared.error)
        },
        _data=prepared,
        _settings=settings,
    )
