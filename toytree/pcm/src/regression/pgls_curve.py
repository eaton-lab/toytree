"""Experimental response-specific phylogenetic regression and shape comparisons.

Fixed observed predictors only. All fits retain the full separable covariance
across species AND responses; response-specific curves are not separate PGLS fits.
"""

import copy
import warnings
from dataclasses import dataclass, field, replace
from itertools import product

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.optimize import minimize, minimize_scalar
from scipy.special import expit

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.pcm.src.regression._pgls_gaussian import covariance_kernel
from toytree.utils import ToytreeError

__all__ = [
    "pgls_sigmoid",
    "compare_pgls_shapes",
    "adjust_pgls_comparisons",
    "PCMCurvePGLSResult",
]


def curve_values(z, shape, cutoffs, widths, q):
    """Return n by q drivers; sigmoid widths span probabilities 0.1 to 0.9."""
    z = np.asarray(z)[:, None]
    if shape == "linear":
        return np.repeat(z, q, axis=1)
    if shape == "step":
        return (z > np.broadcast_to(cutoffs, (q,))).astype(float)
    if shape != "sigmoid":
        raise ToytreeError("shape must be linear, step, or sigmoid.")
    return expit(2 * np.log(9) * (z - cutoffs) / widths)


def response_design(x, drivers):
    """Tip-major design, coefficients ordered (design column, response)."""
    n, q = drivers.shape
    p = x.shape[1] + 1
    design = np.zeros((n, q, p, q))
    for j in range(q):
        design[:, j, :-1, j] = x
        design[:, j, -1, j] = drivers[:, j]
    return design.reshape(n * q, p * q)


def sur_profile(y, designs, covariance, max_iter=1000):
    """Fit iterated SUR ML with three deterministic covariance starts.

    Conditional coefficients solve GLS; conditional Sigma is residual SS/n.
    Multiple starts are numerical safeguards, not a proof of a global optimum.
    All iterations preserve the cross-response covariance.
    """
    n, q = y.shape
    p = designs.shape[-1]
    L = np.linalg.cholesky(covariance)
    wy = solve_triangular(L, y, lower=True)
    wx = np.stack(
        [solve_triangular(L, designs[:, j], lower=True) for j in range(q)], axis=1
    )
    if n - p < q or any(np.linalg.matrix_rank(wx[:, j]) != p for j in range(q)):
        raise ToytreeError("Rank-deficient design or insufficient residual rank.")
    initial = np.column_stack(
        [np.linalg.lstsq(wx[:, j], wy[:, j], rcond=None)[0] for j in range(q)]
    )
    starts = [initial]
    if q == 2:
        # Use GLS solutions under distinct correlations as alternative starts.
        scales = np.std(wy - np.einsum("njp,pj->nj", wx, initial), axis=0)
        for rho in [-0.7, 0.7]:
            S = np.outer(scales, scales) * np.array([[1, rho], [rho, 1]])
            starts.append(_sur_beta(wx, wy, S))
    records, fits = [], []
    for start in starts:
        beta = start
        previous = -np.inf
        for iteration in range(max_iter):
            residual = wy - np.einsum("njp,pj->nj", wx, beta)
            S = residual.T @ residual / n
            if not np.isfinite(S).all():
                raise ToytreeError(
                    "Nonfinite residual covariance during SUR iteration."
                )
            LS = np.linalg.cholesky(S)
            ll = -0.5 * (
                n * q * (np.log(2 * np.pi) + 1)
                + q * 2 * np.log(L.diagonal()).sum()
                + n * 2 * np.log(LS.diagonal()).sum()
            )
            if np.isfinite(previous) and abs(ll - previous) <= 1e-10 * (1 + abs(ll)):
                break
            previous = ll
            beta = _sur_beta(wx, wy, S)
        residual = wy - np.einsum("njp,pj->nj", wx, beta)
        S = residual.T @ residual / n
        ll = -0.5 * (
            n * q * (np.log(2 * np.pi) + 1)
            + q * 2 * np.log(L.diagonal()).sum()
            + n * np.linalg.slogdet(S)[1]
        )
        if not np.isfinite(ll):
            raise ToytreeError("Nonfinite SUR likelihood.")
        success = iteration < max_iter - 1
        records.append(
            dict(success=success, iterations=iteration + 1, log_likelihood=ll)
        )
        fits.append(
            dict(beta=beta.copy(), sigma=S, log_likelihood=float(ll), converged=success)
        )
    best = max(fits, key=lambda f: f["log_likelihood"])
    best["converged"] = all(r["success"] for r in records)
    best["records"] = records
    return best


def _sur_beta(x, y, sigma):
    """Solve whitened joint GLS without squaring the design condition number."""
    n, q, p = x.shape
    design = np.zeros((n, q, p, q))
    for j in range(q):
        design[:, j, :, j] = x[:, j]
    factor = np.linalg.cholesky(sigma)
    inverse_factor = solve_triangular(factor, np.eye(q), lower=True)
    white_design = np.einsum("jk,nkpa->njpa", inverse_factor, design).reshape(
        n * q, p * q
    )
    white_y = (y @ inverse_factor.T).ravel()
    beta, _, rank, _ = np.linalg.lstsq(white_design, white_y, rcond=None)
    if rank != p * q:
        raise ToytreeError("Rank-deficient response-specific GLS design.")
    return beta.reshape(p, q)


def _designs(data, driver):
    return np.concatenate(
        [np.repeat(data.x[:, None, :], driver.shape[1], axis=1), driver[:, :, None]],
        axis=2,
    )


def _fit_driver(data, driver, settings):
    from .pgls_multivariate import _fit

    if np.all(driver == driver[:, :1]):
        f = _fit(
            replace(
                data,
                x=np.column_stack([data.x, driver[:, 0]]),
                columns=(*data.columns, "curve"),
            ),
            **settings,
        )
        return f
    designs = _designs(data, driver)
    records, fits = [], []

    def evaluate(lam):
        try:
            fit = sur_profile(
                data.y,
                designs,
                covariance_kernel(data.kernel, lam),
                settings["max_iter"],
            )
            fit["lambda_"] = float(lam)
            fits.append(fit)
            records.append(
                dict(
                    lambda_=lam,
                    success=fit["converged"],
                    log_likelihood=fit["log_likelihood"],
                )
            )
            return -fit["log_likelihood"]
        except (ValueError, np.linalg.LinAlgError, ToytreeError):
            records.append(dict(lambda_=lam, success=False, log_likelihood=np.nan))
            return np.inf

    failed = False
    if settings["fixed"] is not None:
        evaluate(settings["fixed"])
    else:
        grid = np.linspace(*settings["bounds"], 17)
        vals = np.array([evaluate(v) for v in grid])
        for i in range(1, len(grid) - 1):
            if (
                np.isfinite(vals[i])
                and vals[i] <= vals[i - 1]
                and vals[i] <= vals[i + 1]
            ):
                opt = minimize_scalar(
                    evaluate,
                    bounds=(grid[i - 1], grid[i + 1]),
                    method="bounded",
                    options={"xatol": 1e-8, "maxiter": settings["max_iter"]},
                )
                failed |= not opt.success
    if not fits:
        raise ToytreeError("No finite SUR fit.")
    best = max(fits, key=lambda f: f["log_likelihood"])
    best["converged"] &= not failed and all(r["success"] for r in records)
    best["records"] = records
    return best


def _bounds(value, name, positive=False):
    try:
        if np.iscomplexobj(value):
            raise ValueError()
        a = np.asarray(value, float)
        if (
            a.shape != (2,)
            or not np.isfinite(a).all()
            or a[0] >= a[1]
            or (positive and a[0] <= 0)
        ):
            raise ValueError()
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            f"{name} requires two finite increasing bounds"
            + (" greater than zero." if positive else ".")
        ) from exc
    return tuple(a)


def _curve_search(data, values, partitions, settings, spec):
    q = data.y.shape[1]
    shape, structure = spec["shape"], spec["cutoffs"]
    records, candidates = [], []
    if shape == "linear":
        driver = curve_values(values, shape, None, None, q)
        fit = _fit_driver(data, driver, settings)
        return (
            fit,
            np.full(q, np.nan),
            np.full(q, np.nan),
            pd.DataFrame(),
            fit["converged"],
        )
    if shape == "step":
        combinations = (
            ((i,) * q for i in range(len(partitions)))
            if structure == "shared"
            else product(range(len(partitions)), repeat=q)
        )
        for indices in combinations:
            # Result construction replaces lower bounds with display cutoffs.
            tau = partitions.iloc[list(indices)].lower.to_numpy(copy=True)
            row = dict(
                partitions=tuple(indices),
                cutoff=tuple(partitions.iloc[list(indices)].cutoff),
                n_low=tuple(partitions.iloc[list(indices)].n_low),
                n_high=tuple(partitions.iloc[list(indices)].n_high),
                success=False,
                log_likelihood=np.nan,
                error="",
            )
            try:
                f = _fit_driver(
                    data, curve_values(values, shape, tau, None, q), settings
                )
                row.update(
                    success=f["converged"],
                    log_likelihood=f["log_likelihood"],
                    lambda_=f["lambda_"],
                )
                candidates.append((f, tau, np.full(q, np.nan), tuple(indices)))
            except (ValueError, np.linalg.LinAlgError, ToytreeError) as exc:
                row["error"] = str(exc)
            records.append(row)
    else:
        cb, wb = spec["cutoff_bounds"], spec["width_bounds"]
        k = 1 if structure == "shared" else q
        bounds = [cb] * k + [tuple(np.log(wb))] * q
        if settings["fixed"] is None:
            bounds.append(settings["bounds"])
        # Deterministic location/width starts; this is not an exhaustive search.
        locations = np.clip(np.quantile(values, [0.25, 0.5, 0.75]), *cb)
        starts = product(
            product(np.unique(locations), repeat=k),
            [wb[0], np.sqrt(wb[0] * wb[1]), wb[1]],
        )
        for locations, width in starts:
            initial = [*locations, *np.repeat(np.log(width), q)]
            if settings["fixed"] is None:
                initial.append(np.mean(settings["bounds"]))

            def evaluate(theta, output=False):
                tau = np.broadcast_to(theta[:k], (q,))
                widths = np.exp(theta[k : k + q])
                lam = settings["fixed"] if settings["fixed"] is not None else theta[-1]
                try:
                    driver = curve_values(values, "sigmoid", tau, widths, q)
                    f = sur_profile(
                        data.y,
                        _designs(data, driver),
                        covariance_kernel(data.kernel, lam),
                        settings["max_iter"],
                    )
                    f["lambda_"] = float(lam)
                    return (f, tau.copy(), widths) if output else -f["log_likelihood"]
                except (ValueError, np.linalg.LinAlgError, ToytreeError):
                    if output:
                        raise
                    return np.inf

            with warnings.catch_warnings(record=True) as numerical_warnings:
                warnings.simplefilter("always", RuntimeWarning)
                opt = minimize(
                    evaluate,
                    initial,
                    method="L-BFGS-B",
                    bounds=bounds,
                    options={"maxiter": settings["max_iter"], "ftol": 1e-11},
                )
                attempts = [
                    dict(
                        method="L-BFGS-B",
                        success=bool(opt.success),
                        message=str(opt.message),
                        objective=float(opt.fun),
                    )
                ]
                # Nearly saturated sigmoid profiles can defeat finite-difference
                # line searches. A bounded derivative-free retry is part of the
                # declared fitting algorithm, including every bootstrap refit.
                # Preserve the initial failure instead of silently dropping it.
                if not opt.success or not np.isfinite(opt.fun):
                    start = opt.x if np.isfinite(opt.fun) else initial
                    retry = minimize(
                        evaluate,
                        start,
                        method="Powell",
                        bounds=bounds,
                        options={
                            "maxiter": settings["max_iter"],
                            "ftol": 1e-10,
                            "xtol": 1e-8,
                        },
                    )
                    attempts.append(
                        dict(
                            method="Powell",
                            success=bool(retry.success),
                            message=str(retry.message),
                            objective=float(retry.fun),
                        )
                    )
                    # A completed retry must not lose an already-found solution.
                    if (
                        retry.success
                        and np.isfinite(retry.fun)
                        and (not np.isfinite(opt.fun) or retry.fun <= opt.fun + 1e-7)
                    ):
                        opt = retry
            row = dict(
                start=len(records),
                initial=tuple(initial),
                success=False,
                log_likelihood=np.nan,
                error=str(opt.message),
                optimizer_attempts=attempts,
                numerical_warnings=tuple(
                    sorted(set(str(w.message) for w in numerical_warnings))
                ),
            )
            try:
                f, tau, widths = evaluate(opt.x, True)
                f["converged"] &= bool(opt.success)
                row.update(
                    success=f["converged"],
                    log_likelihood=f["log_likelihood"],
                    lambda_=f["lambda_"],
                    cutoff=tuple(tau),
                    width=tuple(widths),
                    boundary=bool(
                        any(
                            np.isclose(v, lo) or np.isclose(v, hi)
                            for v, (lo, hi) in zip(opt.x, bounds)
                        )
                    ),
                    covariance_iterations=f["records"],
                )
                if not f["converged"] and opt.success:
                    row["error"] = "Residual covariance/GLS iteration incomplete."
                candidates.append((f, tau, widths, None))
            except (ValueError, np.linalg.LinAlgError, ToytreeError) as exc:
                row["error"] = str(exc)
            records.append(row)
    if not candidates:
        raise ToytreeError("Every curve candidate failed.")
    best = max(candidates, key=lambda v: v[0]["log_likelihood"])
    frame = pd.DataFrame(records)
    frame["loglik_loss"] = best[0]["log_likelihood"] - frame.log_likelihood
    return *best[:3], frame, bool(frame.success.all())


@dataclass
class PCMCurvePGLSResult:
    """Selected curve ML fit. Cutoff intervals are not confidence intervals."""

    params: pd.DataFrame
    sigma: pd.DataFrame
    fittedvalues: pd.DataFrame
    cutoff: pd.Series
    width: pd.Series
    threshold_interval: pd.DataFrame
    profile: pd.DataFrame
    complete: bool
    specification: dict
    diagnostics: dict
    _data: object = field(repr=False)
    _values: np.ndarray = field(repr=False)
    _partitions: pd.DataFrame = field(repr=False)
    _settings: dict = field(repr=False)
    _fit: dict = field(repr=False)
    _spec: dict = field(repr=False)
    _tau: np.ndarray = field(repr=False)
    _width: np.ndarray = field(repr=False)

    def linear_fit(self):
        """Fit the continuous comparator to the same data and nuisance design."""
        return _make_result(
            self._data,
            self._values,
            self._partitions,
            self._settings,
            dict(shape="linear", cutoffs="shared"),
        )

    def compare_linear(self, nrep=999, seed=None):
        """Bootstrap this curve against its fully refitted linear comparator."""
        null = self.linear_fit()
        return compare_pgls_shapes(null, self, nrep=nrep, seed=seed)

    def compare(self, null, nrep=999, seed=None):
        """Bootstrap the declared fitted null against this alternative."""
        return compare_pgls_shapes(null, self, nrep=nrep, seed=seed)


def _make_result(data, values, partitions, settings, spec):
    fit, tau, widths, profile, complete = _curve_search(
        data, values, partitions, settings, spec
    )
    driver = curve_values(values, spec["shape"], tau, widths, data.y.shape[1])
    fitted = np.einsum("njp,pj->nj", _designs(data, driver), fit["beta"])
    intervals = pd.DataFrame(
        index=data.responses, columns=["lower", "upper"], dtype=float
    )
    if spec["shape"] == "step":
        for j, name in enumerate(data.responses):
            r = partitions.loc[partitions.lower == tau[j]].iloc[0]
            intervals.loc[name] = [r.lower, r.upper]
            tau[j] = r.cutoff
    D = response_design(data.x, driver)
    V = np.kron(covariance_kernel(data.kernel, fit["lambda_"]), fit["sigma"])
    amplitude_signal = np.full(data.y.shape[1], np.nan)
    try:
        covariance_beta = np.linalg.inv(D.T @ np.linalg.solve(V, D))
        amplitude_signal = np.abs(fit["beta"][-1]) / np.sqrt(
            np.diag(covariance_beta)[-data.y.shape[1] :]
        )
    except np.linalg.LinAlgError:
        pass
    diagnostic = dict(
        lambda_=fit["lambda_"],
        lambda_settings=copy.deepcopy(settings),
        log_likelihood=fit["log_likelihood"],
        normalization_height=data.height,
        conditional_amplitude_signal=pd.Series(amplitude_signal, index=data.responses),
        weak_amplitude=pd.Series(
            ~np.isfinite(amplitude_signal) | (amplitude_signal < 2),
            index=data.responses,
        ),
        note=(
            "Conditional amplitude signal is descriptive, not selection-adjusted "
            "inference. Multistart convergence does not establish global optimality."
        ),
    )
    if spec["shape"] == "sigmoid":
        hit = (
            np.isclose(widths, spec["width_bounds"][0])
            | np.isclose(widths, spec["width_bounds"][1])
            | np.isclose(tau, spec["cutoff_bounds"][0])
            | np.isclose(tau, spec["cutoff_bounds"][1])
        )
        diagnostic["boundary_sensitive"] = pd.Series(hit, index=data.responses)
        diagnostic["weak_width"] = pd.Series(
            hit | (~np.isfinite(amplitude_signal)) | (amplitude_signal < 2),
            index=data.responses,
        )
        diagnostic["near_optimal_starts"] = profile.loc[profile.loglik_loss <= 2].copy()
        nearby = profile.loc[(profile.loglik_loss <= 2) & profile.success, "width"]
        spread = np.ones(data.y.shape[1])
        if len(nearby):
            matrix = np.asarray(nearby.tolist(), dtype=float)
            spread = matrix.max(axis=0) / matrix.min(axis=0)
        diagnostic["near_optimal_width_ratio"] = pd.Series(spread, index=data.responses)
        diagnostic["weak_width"] |= (spread > 2) | (np.unique(values).size < 4)

        diagnostic["near_optimal_note"] = (
            "Log-likelihood loss <=2 is a descriptive competing-optimum flag, "
            "not a confidence set."
        )
    return PCMCurvePGLSResult(
        pd.DataFrame(
            fit["beta"], index=(*data.columns, "curve"), columns=data.responses
        ),
        pd.DataFrame(fit["sigma"], index=data.responses, columns=data.responses),
        pd.DataFrame(fitted, index=data.tips, columns=data.responses),
        pd.Series(tau, index=data.responses),
        pd.Series(widths, index=data.responses),
        intervals,
        profile,
        complete,
        dict(
            copy.deepcopy(spec),
            formula=data.formula,
            responses=data.responses,
            retained_tips=data.tips,
        ),
        diagnostic,
        copy.deepcopy(data),
        values.copy(),
        partitions.copy(),
        settings.copy(),
        copy.deepcopy(fit),
        copy.deepcopy(spec),
        tau.copy(),
        widths.copy(),
    )


def _from_threshold(fit):
    if isinstance(fit, PCMCurvePGLSResult):
        return fit
    from .pgls_threshold import PCMThresholdPGLSResult

    if not isinstance(fit, PCMThresholdPGLSResult):
        raise ToytreeError("Expected threshold or sigmoid fit.")
    if not fit.complete:
        raise ToytreeError("Comparison requires complete observed fits.")
    # Refit from private snapshots; public display mutations cannot alter inference.
    return _make_result(
        fit._data,
        fit._values,
        fit._partitions,
        fit._settings,
        dict(shape="step", cutoffs="shared"),
    )


@add_subpackage_method(PhyloCompAPI)
def pgls_sigmoid(
    tree,
    responses,
    predictor,
    formula="~1",
    data=None,
    *,
    cutoff_bounds,
    width_bounds,
    cutoffs="shared",
    lambda_=None,
    lambda_bounds=(0.0, 1.0),
    max_iter=1000,
):
    """Fit a logistic mean curve; widths are 10--90% intervals in predictor units.

    Explicit finite bounds are held fixed in bootstraps. A bound hit indicates
    sensitivity, not a resolved transition width. Separate cutoffs support q=2.
    One width per response is estimated under either cutoff structure.
    """
    from .pgls_threshold import _prepare_fixed_predictor

    if cutoffs not in ("shared", "response_specific"):
        raise ToytreeError("Unknown cutoff structure.")
    cb, wb = (
        _bounds(cutoff_bounds, "cutoff_bounds"),
        _bounds(width_bounds, "width_bounds", True),
    )
    prepared, values, settings = _prepare_fixed_predictor(
        tree, responses, predictor, formula, data, lambda_, lambda_bounds, max_iter
    )
    if cutoffs == "response_specific" and len(prepared.responses) != 2:
        raise ToytreeError("Separate cutoffs currently require two responses.")
    return _make_result(
        prepared,
        values,
        pd.DataFrame(),
        settings,
        dict(shape="sigmoid", cutoffs=cutoffs, cutoff_bounds=cb, width_bounds=wb),
    )


def compare_pgls_shapes(null, alternative, *, nrep=999, seed=None):
    """Plug-in null bootstrap, repeating BOTH fits/searches on every replicate.

    Same observations, nuisance design, predictor, and tree are required. All
    candidate records and failures are retained; any failure withholds pvalue.
    """
    from .pgls_threshold import PCMThresholdBootstrapResult

    null, alt = _from_threshold(null), _from_threshold(alternative)
    for name in ("tips", "responses", "columns"):
        if getattr(null._data, name) != getattr(alt._data, name):
            raise ToytreeError("Models must have identical labels/designs.")
    for a, b in [
        (null._values, alt._values),
        (null._data.y, alt._data.y),
        (null._data.x, alt._data.x),
        (null._data.kernel, alt._data.kernel),
    ]:
        if not np.array_equal(a, b):
            raise ToytreeError(
                "Models must use the same observations, predictor, design and tree."
            )
    if not null.complete or not alt.complete:
        raise ToytreeError("Comparison requires complete observed fits.")
    if np.unique(null._values).size < 3:
        raise ToytreeError(
            "At least three predictor levels are needed for shape comparison."
        )
    nrep = validate_positive_int(nrep, "nrep")
    rng = get_rng(seed)
    f = null._fit
    driver = curve_values(
        null._values,
        null._spec["shape"],
        null._tau,
        null._width,
        len(null._data.responses),
    )
    mean = np.einsum("njp,pj->nj", _designs(null._data, driver), f["beta"])
    L = np.linalg.cholesky(covariance_kernel(null._data.kernel, f["lambda_"]))
    S = np.linalg.cholesky(f["sigma"])
    observed = 2 * (alt._fit["log_likelihood"] - f["log_likelihood"])
    records, profiles = [], []
    for rep in range(nrep):
        y = mean + L @ rng.normal(size=mean.shape) @ S.T
        row = dict(replicate=rep, success=False, statistic=np.nan, error="")
        fitted = []
        try:
            for name, model in [("null", null), ("alternative", alt)]:
                result = _curve_search(
                    replace(model._data, y=y),
                    model._values,
                    model._partitions,
                    model._settings,
                    model._spec,
                )
                fitted.append(result)
                profiles.append(result[3].assign(replicate=rep, model=name))
            row.update(
                success=bool(all(r[4] for r in fitted)),
                statistic=2
                * (fitted[1][0]["log_likelihood"] - fitted[0][0]["log_likelihood"]),
            )
            if not row["success"]:
                row["error"] = "Incomplete model search."
        except (ValueError, np.linalg.LinAlgError, ToytreeError) as exc:
            row["error"] = str(exc)
        records.append(row)
    frame = pd.DataFrame(records)
    complete = bool(frame.success.all())
    p = (1 + np.sum(frame.statistic >= observed)) / (nrep + 1) if complete else None
    return PCMThresholdBootstrapResult(
        observed,
        p,
        np.sqrt(p * (1 - p) / nrep) if complete else None,
        complete,
        frame,
        pd.concat(profiles, ignore_index=True) if profiles else pd.DataFrame(),
        method="Parametric bootstrap under declared null; "
        "both complete searches refitted",
    )


def adjust_pgls_comparisons(comparisons):
    """Holm adjustment across the entire prespecified named comparison family."""
    if not comparisons:
        return pd.DataFrame(columns=["pvalue", "complete", "pvalue_holm"]).rename_axis(
            "comparison"
        )
    frame = pd.DataFrame(
        [
            dict(comparison=k, pvalue=v.pvalue, complete=v.complete)
            for k, v in comparisons.items()
        ]
    ).set_index("comparison")
    frame["pvalue_holm"] = np.nan
    if len(frame) and frame.complete.all() and frame.pvalue.notna().all():
        order = np.argsort(frame.pvalue.to_numpy())
        adjusted = np.minimum(
            1,
            np.maximum.accumulate(
                frame.pvalue.to_numpy()[order] * (len(frame) - np.arange(len(frame)))
            ),
        )
        frame.iloc[order, frame.columns.get_loc("pvalue_holm")] = adjusted
    return frame
