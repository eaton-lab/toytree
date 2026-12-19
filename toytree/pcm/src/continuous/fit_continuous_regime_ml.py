"""Gaussian BM and OU inference with supplied child-edge evolutionary regimes."""

import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import (
    align_series,
    cholesky,
    tip_values,
    validate_bounds,
    validate_tree,
)
from toytree.pcm.src._shared.aic_table import PCMModelResult
from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_bool,
    validate_feature_name,
    validate_finite_float,
    validate_positive_int,
    validate_state_labels,
)
from toytree.pcm.src.continuous._gaussian_tree import (
    ScalarGaussianTree,
    condition_gaussian,
    profile_gaussian_mean,
)
from toytree.pcm.src.discrete._ctmc_fit import (
    observation_fingerprint,
    select_rate_start,
)
from toytree.utils import ToytreeError

__all__ = [
    "PCMContinuousRegimeMLFitResult",
    "fit_continuous_regime_ml",
    "infer_ancestral_states_continuous_regime_ml",
]


def _sharing(model, shared):
    """Validate the explicitly supported first-release parameter structures."""
    if not isinstance(model, str) or model.upper() not in {"BM", "OU"}:
        raise ToytreeError("model must be BM or OU.")
    model = model.upper()
    if shared is None:
        shared = () if model == "BM" else ("sigma2", "alpha")
    if isinstance(shared, str):
        raise ToytreeError(
            "shared must be a sequence of parameter names, not a string."
        )
    try:
        names = tuple(shared)
        unique = set(names)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("shared must contain parameter names.") from exc
    if len(unique) != len(names):
        raise ToytreeError("shared parameter names must be unique.")
    allowed = (
        [set(), {"sigma2"}]
        if model == "BM"
        else [{"sigma2", "alpha"}, {"sigma2", "alpha", "optimum"}]
    )
    if unique not in allowed:
        raise ToytreeError(
            "BM supports separate or shared sigma2. OU currently requires shared "
            "sigma2 and alpha, with separate or shared optima."
        )
    return model, tuple(
        name for name in ["sigma2", "alpha", "optimum"] if name in unique
    )


class RegimeGaussianModel:
    """Fit tip observations using edgewise affine Gaussian transitions."""

    def __init__(
        self, tree, data, regime, model, shared, root_state, y_stderr, bounds_alpha
    ):
        self.tree = validate_tree(tree)
        self.model, self.shared = _sharing(model, shared)
        self.bounds_alpha = validate_bounds(
            bounds_alpha, "bounds_alpha", nonnegative=True
        )
        self.root_input = (
            None
            if root_state is None
            else validate_finite_float(root_state, "root_state")
        )
        self.data = align_series(tree, data, numeric=True, complete=True)
        if self.data.iloc[tree.ntips :].notna().any():
            raise ToytreeError(
                "Regime models require tip-only observations; "
                "use root_state for a known root."
            )
        self.name = validate_feature_name(
            self.data.name if self.data.name is not None else "X"
        )
        self.y = self.data.iloc[: tree.ntips].to_numpy()
        self.regime = align_series(tree, regime)
        if self.regime.iloc[:-1].isna().any():
            raise ToytreeError("Every non-root node requires an incoming-edge regime.")
        needs_root = self.model == "OU" and self.root_input is None
        if needs_root and pd.isna(self.regime.iloc[-1]):
            raise ToytreeError("OU with root_state=None requires a root regime label.")
        used = self.regime if needs_root else self.regime.iloc[:-1]
        try:
            labels = pd.unique(used.dropna()).tolist()
            self.labels = tuple(validate_state_labels(labels, len(labels)))
        except (TypeError, ValueError) as exc:
            raise ToytreeError(
                "Regime labels must be homogeneous unique strings or integers."
            ) from exc
        self.codes = np.array(
            [
                self.labels.index(v) if not pd.isna(v) and v in self.labels else -1
                for v in self.regime
            ]
        )
        self.root_regime = self.labels[self.codes[-1]] if self.codes[-1] >= 0 else None
        self.error = np.zeros(tree.ntips)
        if y_stderr is not None:
            if isinstance(y_stderr, Mapping):
                y_stderr = pd.Series(y_stderr)
            if not isinstance(y_stderr, (str, pd.Series)):
                raise ToytreeError(
                    "y_stderr must be an identity-labeled Series, "
                    "mapping or feature name."
                )
            self.error = tip_values(tree, y_stderr, name="y_stderr", nonnegative=True)
        positive = [node.dist for node in tree[:-1] if node.dist > 0]
        if not positive:
            raise ToytreeError(
                "Positive branch duration is required to identify evolutionary rates."
            )
        if self.root_input is None and np.ptp(self.y) == 0 and not self.error.any():
            raise ToytreeError(
                "Constant traits without measurement error have "
                "no finite Gaussian ML optimum."
            )
        self.engine = ScalarGaussianTree(tree)
        times = np.zeros(tree.nnodes)
        for node in self.engine.preorder:
            if node.up is not None:
                times[node.idx] = times[node.up.idx] + node.dist
        self.height = float(max(times))
        self.rate_scale = max(
            float(np.var(self.y)), float(np.mean(self.error**2)), np.finfo(float).eps
        ) / np.mean(positive)
        self.nrates = (
            1
            if ("sigma2" in self.shared or len(self.labels) == 1)
            else len(self.labels)
        )
        self.nmeans = (
            int(self.root_input is None)
            if self.model == "BM"
            else (1 if "optimum" in self.shared else len(self.labels))
        )
        self.profile_scale = self.nrates == 1 and not self.error.any()
        # A regime whose diffusion never enters any positive edge has no rate
        # information. Shared diffusion can still be identified elsewhere.
        if self.nrates > 1:
            for i, label in enumerate(self.labels):
                if not any(n.dist > 0 and self.codes[n.idx] == i for n in tree[:-1]):
                    raise ToytreeError(
                        f"No positive duration for regime {label!r} diffusion."
                    )
        self.fingerprint = observation_fingerprint(
            tree,
            np.column_stack([self.y, self.error]),
            [
                self.labels,
                self.codes.tolist(),
                self.model,
                self.shared,
                self.root_input,
            ],
        )

    def moments(self, sigma2, alpha, indices):
        """Return covariance and all-node mean design at fixed parameters."""
        sigma2 = np.asarray(sigma2, dtype=float)
        if (
            sigma2.shape != (len(self.labels),)
            or not np.isfinite(sigma2).all()
            or (sigma2 < 0).any()
        ):
            raise ToytreeError(
                "sigma2 must be a finite nonnegative rate for each regime."
            )
        alpha = float(alpha)
        if not np.isfinite(alpha) or alpha < 0:
            raise ToytreeError("alpha must be finite and nonnegative.")
        n = self.tree.nnodes
        attenuation, innovation = np.ones(n), np.zeros(n)
        edge_design = np.zeros((n, self.nmeans))
        root_design = np.zeros(self.nmeans)
        root_offset = 0.0 if self.root_input is None else self.root_input
        if self.model == "BM" and self.root_input is None:
            root_design[0] = 1
        elif self.model == "OU" and self.root_input is None:
            root_design[0 if "optimum" in self.shared else self.codes[-1]] = 1
        for node in self.tree[:-1]:
            idx, duration, regime = node.idx, node.dist, self.codes[node.idx]
            if self.model == "OU":
                attenuation[idx] = np.exp(-alpha * duration)
                weight = -np.expm1(-alpha * duration)
                edge_design[idx, 0 if "optimum" in self.shared else regime] = weight
                integral = (
                    duration
                    if alpha == 0
                    else -np.expm1(-2 * alpha * duration) / (2 * alpha)
                )
            else:
                integral = duration
            innovation[idx] = sigma2[regime] * integral
        covariance = self.engine.covariance(attenuation, innovation, indices)
        design, offset = self.engine.mean_design(
            attenuation, edge_design, root_design, root_offset
        )
        return covariance, design, offset

    def evaluate(self, sigma2, alpha=0.0, profile_scale=False):
        """Evaluate the exact likelihood with GLS-profiled linear mean parameters."""
        sigma2 = np.asarray(sigma2, dtype=float)
        covariance, design, offset = self.moments(
            sigma2, alpha, list(range(self.tree.ntips))
        )
        covariance.flat[:: self.tree.ntips + 1] += self.error**2
        fit = profile_gaussian_mean(
            self.y, covariance, design[: self.tree.ntips], offset[: self.tree.ntips]
        )
        if profile_scale:
            residual = self.y - fit["mean"]
            from scipy.linalg import solve_triangular

            whitened = solve_triangular(fit["factor"], residual, lower=True)
            scale = float(whitened @ whitened / self.tree.ntips)
            if scale <= np.finfo(float).tiny:
                raise ToytreeError(
                    "A perfect fitted mean has no finite Gaussian diffusion optimum."
                )
            sigma2 = sigma2 * scale
            fit["log_likelihood"] = -0.5 * (
                self.tree.ntips * (np.log(2 * np.pi * scale) + 1)
                + 2 * np.log(np.diag(fit["factor"])).sum()
            )
        # A zero tip-design column cannot define an ancestral mean if that
        # column is nonzero at an internal node (e.g. a lost root effect).
        unknown = ~fit["active"]
        if unknown.any() and np.any(design[:, unknown] != 0):
            raise ToytreeError(
                "Some ancestral means are unidentified; "
                "supply root_state or share optima."
            )
        fit.update(sigma2=sigma2, alpha=float(alpha), design=design, offset=offset)
        return fit

    def fit(self, nstarts, max_iter, seed):
        """Optimize covariance parameters, checking all allowed scalar endpoints."""
        nstarts = validate_positive_int(nstarts, "nstarts")
        max_iter = validate_positive_int(max_iter, "max_iter")
        rng = get_rng(seed)
        # Check structural mean rank before treating bad optimization candidates
        # as invalid parameter values. Zero-weight optima at alpha=0 are allowed.
        probe_alpha = (
            float(np.clip(1.0 / self.height, *self.bounds_alpha))
            if self.model == "OU"
            else 0.0
        )
        self.evaluate(np.ones(len(self.labels)) * self.rate_scale, probe_alpha)
        if self.nrates > 1:
            bases = []
            for i in range(self.nrates):
                rates = np.zeros(self.nrates)
                rates[i] = 1.0
                basis = self.moments(rates, probe_alpha, range(self.tree.ntips))[0]
                bases.append(basis.ravel())
            matrix = np.column_stack(bases)
            scale = np.max(np.abs(matrix), axis=0)
            if (scale == 0).any() or np.linalg.matrix_rank(
                matrix / scale
            ) < self.nrates:
                raise ToytreeError(
                    "Regime diffusion covariance design is rank deficient; "
                    "share sigma2 or revise the supplied regimes."
                )
        records, fits = [], []
        nscale = 0 if self.profile_scale else self.nrates
        bounds = [(0, np.inf)] * nscale
        if self.model == "OU":
            bounds.append(tuple(v * self.height for v in self.bounds_alpha))

        def unpack(values):
            sigma = (
                np.ones(len(self.labels))
                if self.profile_scale
                else (
                    np.repeat(values[0], len(self.labels))
                    if self.nrates == 1
                    else np.asarray(values[:nscale])
                )
                * self.rate_scale
            )
            alpha = values[-1] / self.height if self.model == "OU" else 0.0
            return sigma, alpha

        def search(initial, fixed, label):
            free = [i for i in range(len(initial)) if i not in fixed]
            initial = np.array(initial, dtype=float, copy=True)
            for index, value in fixed.items():
                initial[index] = value

            def evaluate_free(values):
                vector = initial.copy()
                vector[free] = values
                sigma, alpha = unpack(vector)
                return self.evaluate(
                    sigma, alpha, profile_scale=self.profile_scale
                ), vector

            def objective(values):
                try:
                    return -evaluate_free(values)[0]["log_likelihood"]
                except ToytreeError:
                    return np.inf

            invalid_face = False
            if any(index < nscale and value == 0 for index, value in fixed.items()):
                # In BM, changing the remaining positive rates cannot change
                # the support of a sum of PSD edge covariances. In supported
                # OU models diffusion is shared, so fixing it to zero removes
                # all process covariance. A singular face cannot be repaired
                # by optimizing its remaining parameters.
                sigma, alpha = unpack(initial)
                covariance = self.moments(sigma, alpha, range(self.tree.ntips))[0]
                covariance.flat[:: self.tree.ntips + 1] += self.error**2
                try:
                    cholesky(covariance)
                except ToytreeError:
                    invalid_face = True
            if free and not invalid_face:
                with np.errstate(invalid="ignore", divide="ignore"):
                    result = minimize(
                        objective,
                        initial[free],
                        method="Powell",
                        bounds=[bounds[i] for i in free],
                        options={"maxiter": max_iter, "xtol": 1e-8, "ftol": 1e-10},
                    )
                values, success, message = result.x, result.success, str(result.message)
                nit, nfev = int(result.nit), int(result.nfev)
            else:
                values, success, message, nit, nfev = (
                    initial[free],
                    not invalid_face,
                    "singular covariance face"
                    if invalid_face
                    else "analytic profile / fixed endpoint",
                    0,
                    1,
                )
            try:
                fit, vector = evaluate_free(values)
                ll = fit["log_likelihood"]
                success = bool(success and np.isfinite(ll))
            except ToytreeError as exc:
                fit, vector, ll, success, message = (
                    None,
                    initial,
                    -np.inf,
                    False,
                    str(exc),
                )
            records.append(
                dict(
                    start=label,
                    log_likelihood=ll,
                    converged=success,
                    optimizer_message=message,
                    nit=nit,
                    nfev=nfev,
                    parameters=vector.tolist(),
                )
            )
            fits.append(fit)

        if not bounds:
            search([], {}, "analytic")
        else:
            for index in range(nstarts):
                initial = np.ones(len(bounds))
                if nscale:
                    initial[:nscale] = (
                        np.exp(rng.normal(0, 0.7, nscale)) if index else 1.0
                    )
                if self.model == "OU":
                    initial[-1] = np.clip([0.1, 1.0, 3.0][index % 3], *bounds[-1])
                search(initial, {}, index)
            current = select_rate_start(records)
            initial = np.array(current["parameters"])
            if self.model == "OU":
                for endpoint in bounds[-1]:
                    search(
                        initial,
                        {len(bounds) - 1: endpoint},
                        f"alpha={endpoint / self.height:g}",
                    )
            # Explicit zero-diffusion faces can be proper densities with
            # observation error or positive diffusion on the other edges.
            for index in range(nscale):
                search(initial, {index: 0.0}, f"sigma2[{index}]=0")
        selected = select_rate_start(records)
        # Prefer an explicitly evaluated endpoint when its likelihood ties
        # the optimum to floating-point precision. This preserves true zeros
        # instead of reporting an optimizer's arbitrary 1e-17 diffusion rate.
        tolerance = 32 * np.finfo(float).eps * max(1.0, abs(selected["log_likelihood"]))
        for candidate in records:
            if (
                isinstance(candidate["start"], str)
                and candidate["converged"]
                and np.isfinite(candidate["log_likelihood"])
                and abs(candidate["log_likelihood"] - selected["log_likelihood"])
                <= tolerance
            ):
                selected = candidate
        fit = fits[next(i for i, r in enumerate(records) if r is selected)]
        if fit is None:
            raise ToytreeError(
                "No finite regime-model fit: " + selected["optimizer_message"]
            )
        fit["diagnostics"] = selected
        fit["starts"] = pd.DataFrame(records)
        return fit


@dataclass(repr=False)
class PCMContinuousRegimeMLFitResult(PCMModelResult):
    """Gaussian regime-model estimates and conditional-inference configuration.

    ``parameter_table`` reports sigma2 (trait-squared/time), alpha (1/time),
    and OU optimum (trait units) by regime. ``root_state`` is fixed or fitted
    according to ``root_state_input`` and ``root_regime``. Mean parameters
    inactive at alpha=0 are NaN in the table; they are not identified estimates.
    ``mean_design_rank`` and ``mean_design_condition`` describe the fitted mean
    design. No parameter standard errors are implied by optimizer convergence.

    ``nparams`` counts nominal independent rate/mean parameters, including
    boundary parameters. ``optimizer_starts`` retains failed candidates and
    explicit endpoint fits. ``boundary`` flags zero diffusion or an alpha
    endpoint. ``data_fingerprint`` protects reuse of observations, errors,
    regimes, root convention and branch units.
    """

    process_model: str
    nobs: int
    regime_labels: tuple
    shared: tuple
    parameter_table: pd.DataFrame
    root_state: float
    root_state_input: object
    root_regime: object
    bounds_alpha: tuple
    converged: bool
    optimizer_message: str
    optimizer_nit: int
    optimizer_nfev: int
    boundary: bool
    mean_design_rank: int
    mean_design_condition: float
    optimizer_starts: pd.DataFrame
    data_fingerprint: str = field(repr=False)
    _coefficient: np.ndarray = field(repr=False)

    @property
    def simulation_params(self):
        """Return the regime mapping accepted by simulate_continuous_trait."""
        if self.process_model == "BM":
            return self.parameter_table.sigma2.to_dict()
        return {
            label: (row.sigma2, row.alpha)
            for label, row in self.parameter_table.iterrows()
        }

    @property
    def simulation_optimum(self):
        """Return OU optima, rejecting unidentified boundary values."""
        if self.process_model == "BM":
            return None
        if self.parameter_table.optimum.isna().any():
            raise ToytreeError(
                "Some optima are unidentified; simulate the BM boundary "
                "or specify optima explicitly."
            )
        return self.parameter_table.optimum.to_dict()

    def __repr__(self):
        """Summarize the fit while retaining the parameter table and diagnostics."""
        return (
            f"PCMContinuousRegimeMLFitResult(model={self.model!r}, "
            f"log_likelihood={self.log_likelihood:.6g}, nparams={self.nparams}, "
            f"converged={self.converged}, boundary={self.boundary})"
        )


def _fit_regime(model, nstarts, max_iter, seed):
    """Create a public result from a validated internal Gaussian model."""
    fit = model.fit(nstarts, max_iter, seed)
    coefficient = fit["coefficient"]
    root = model.root_input
    if root is None:
        root = coefficient[
            0 if (model.model == "BM" or "optimum" in model.shared) else model.codes[-1]
        ]
    optimum = np.full(len(model.labels), np.nan)
    if model.model == "OU":
        values = coefficient.copy()
        values[~fit["active"]] = np.nan
        optimum[:] = values[0] if "optimum" in model.shared else values
    table = pd.DataFrame(
        dict(
            sigma2=fit["sigma2"],
            alpha=fit["alpha"] if model.model == "OU" else np.nan,
            optimum=optimum,
        ),
        index=pd.Index(model.labels, name="regime"),
    )
    diag = fit["diagnostics"]
    boundary = bool(
        (fit["sigma2"] == 0).any()
        or (
            model.model == "OU"
            and any(
                np.isclose(fit["alpha"], b, rtol=0, atol=1e-7 / model.height)
                for b in model.bounds_alpha
            )
        )
    )
    return PCMContinuousRegimeMLFitResult(
        model=("BM1" if model.nrates == 1 else "BMS")
        if model.model == "BM"
        else ("OU1" if model.nmeans == 1 else "OUM"),
        log_likelihood=fit["log_likelihood"],
        nparams=model.nrates + model.nmeans + int(model.model == "OU"),
        process_model=model.model,
        nobs=model.tree.ntips,
        regime_labels=model.labels,
        shared=model.shared,
        parameter_table=table,
        root_state=float(root),
        root_state_input=model.root_input,
        root_regime=model.root_regime,
        bounds_alpha=model.bounds_alpha,
        converged=diag["converged"],
        optimizer_message=diag["optimizer_message"],
        optimizer_nit=diag["nit"],
        optimizer_nfev=int(fit["starts"].nfev.sum()),
        boundary=boundary,
        mean_design_rank=fit["rank"],
        mean_design_condition=fit["condition"],
        optimizer_starts=fit["starts"],
        data_fingerprint=model.fingerprint,
        _coefficient=coefficient.copy(),
    )


@add_subpackage_method(PhyloCompAPI)
def fit_continuous_regime_ml(
    tree,
    data,
    regime,
    model="BM",
    *,
    shared=None,
    root_state=None,
    y_stderr=None,
    bounds_alpha=(0.0, 20.0),
    nstarts=10,
    max_iter=1000,
    seed=None,
):
    """Fit BM diffusion or OU optima under supplied incoming-edge regimes.

    Parameters
    ----------
    tree : ToyTree
        Finite nonnegative branch durations in original time units. Zero edges
        are preserved; singular observed covariance raises without added jitter.
    data : str or pandas.Series
        One complete finite numeric tip trait, aligned by exact node identity.
        Duplicate/ambiguous identities and nonmissing internal observations
        raise; internal fossil conditioning is not implemented in this method.
    regime : str or pandas.Series
        Regime feature or identity-indexed labels. Every nonroot node labels its
        incoming edge, for that entire edge. Labels are homogeneous strings or
        integers. No latent regimes or within-edge regime shifts are inferred.
    model : {"BM", "OU"}, default="BM"
        BM uses a shared root mean and regime-specific diffusion. OU uses
        regime-specific optima with shared attraction and diffusion in v1.
    shared : sequence or None
        BM permits () or ('sigma2',); None means separate diffusion. OU permits
        ('sigma2', 'alpha') or ('sigma2', 'alpha', 'optimum'); None uses the
        first. Other sharing patterns are not implemented. Order is immaterial.
    root_state : float or None
        Known fixed root in trait units. None estimates a BM mean, or conditions
        OU at the fitted optimum of the supplied root regime. That OU case
        requires a root regime label. No stationary root variance is added.
    y_stderr : str, mapping, pandas.Series, or None
        Complete labeled tip standard errors in absolute trait units. Known
        variances enter as SE squared. None means exact observations.
    bounds_alpha : pair, default=(0.0, 20.0)
        Finite ordered nonnegative OU bounds in inverse time units. Both
        endpoints are evaluated; zero is the BM boundary. Rescale with time units.
    nstarts : int, default=10
        Positive number of covariance optimizer starts. Shared-diffusion BM
        without observation error uses an exact analytic profile instead.
    max_iter : int, default=1000
        Positive iteration limit per covariance optimization. All starts and
        explicit zero-diffusion/alpha endpoint candidates remain inspectable.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Restart source using the simulation RNG contract; a Generator advances
        when random starts are drawn.

    Returns
    -------
    PCMContinuousRegimeMLFitResult
        Parameter table, fitted/known root, mean-design diagnostics and all
        optimizer starts. sigma2 is trait-squared/time, alpha is inverse time,
        and optima/root are trait values. Inspect convergence, boundary and
        mean-design conditioning. Inactive boundary optima are reported as NaN;
        convergence does not identify them or supply parameter uncertainty.

    Raises
    ------
    ToytreeError
        For invalid inputs, unidentified mean/rate designs, singular covariance,
        or absence of a finite Gaussian fit. Negative edges are never clamped.
    """
    fitted_model = RegimeGaussianModel(
        tree, data, regime, model, shared, root_state, y_stderr, bounds_alpha
    )
    return _fit_regime(fitted_model, nstarts, max_iter, seed)


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_continuous_regime_ml(
    tree,
    data,
    regime,
    model="BM",
    *,
    shared=None,
    root_state=None,
    y_stderr=None,
    bounds_alpha=(0.0, 20.0),
    nstarts=10,
    max_iter=1000,
    seed=None,
    model_fit=None,
    inplace=False,
):
    """Condition ancestral continuous states under a supplied-regime BM/OU fit.

    Parameters
    ----------
    tree, data, regime :
        As in ``fit_continuous_regime_ml``: original finite nonnegative branch
        durations, complete finite tip observations, and explicit incoming-edge
        regime labels. Labeled inputs align by node identity, not row order.
        Internal observations and missing tips are not supported in v1.
    model, shared, root_state, y_stderr, bounds_alpha : optional
        The fitter's process/sharing constraints, fixed or estimated root, known
        absolute response SEs and inverse-time alpha bounds. See its docstring
        for the supported BM/OU sharing structures and root-regime convention.
    nstarts, max_iter, seed : optional
        Fitting controls as in ``fit_continuous_regime_ml``, ignored when reusing
        model_fit. Random restarts follow the simulator RNG contract.
    model_fit : PCMContinuousRegimeMLFitResult or None
        Reuse without refitting on the same tree, observations, supplied regimes
        and errors. Default-valued model options defer to the result; explicit
        conflicting nondefault options raise. Supply the original y_stderr
        again so observation error is verified with the evidence fingerprint.
    inplace : bool, default=False
        Also store the returned reconstruction columns as tree features.

    Returns
    -------
    dict
        ``model_fit`` and a node-indexed ``data`` table with ``{name}_anc`` and
        ``{name}_anc_var`` in trait and squared-trait units. Means/variances
        condition on estimated parameters and the root convention. Root variance
        is zero; latent tip variance can be positive with measurement error.
        These variances exclude uncertainty in estimated rates, optima and root.

    Raises
    ------
    ToytreeError
        For invalid or mismatched input, unidentified ancestral means or singular
        observed covariance. No adaptive jitter or root-height scaling is used.
    """
    inplace = validate_bool(inplace, "inplace")
    if model_fit is not None:
        if not isinstance(model_fit, PCMContinuousRegimeMLFitResult):
            raise ToytreeError("model_fit must be a PCMContinuousRegimeMLFitResult.")
        entered_model, _ = _sharing(model, None)
        _, entered_shared = _sharing(
            model_fit.process_model if entered_model == "BM" else entered_model, shared
        )
        if (
            (entered_model != "BM" and entered_model != model_fit.process_model)
            or (shared is not None and set(entered_shared) != set(model_fit.shared))
            or (root_state is not None and root_state != model_fit.root_state_input)
            or (
                tuple(bounds_alpha) != (0.0, 20.0)
                and tuple(bounds_alpha) != model_fit.bounds_alpha
            )
        ):
            raise ToytreeError("model_fit conflicts with the requested configuration.")
        model, shared, root_state, bounds_alpha = (
            model_fit.process_model,
            model_fit.shared,
            model_fit.root_state_input,
            model_fit.bounds_alpha,
        )
    fitted_model = RegimeGaussianModel(
        tree, data, regime, model, shared, root_state, y_stderr, bounds_alpha
    )
    if model_fit is None:
        model_fit = _fit_regime(fitted_model, nstarts, max_iter, seed)
    if fitted_model.fingerprint != model_fit.data_fingerprint:
        raise ToytreeError(
            "model_fit tree, observations, regimes or errors do not match."
        )
    alpha = (
        float(model_fit.parameter_table.alpha.iloc[0])
        if fitted_model.model == "OU"
        else 0.0
    )
    covariance, design, offset = fitted_model.moments(
        model_fit.parameter_table.sigma2.to_numpy(), alpha, list(range(tree.nnodes))
    )
    mean = offset + design @ model_fit._coefficient
    means, variances = condition_gaussian(
        fitted_model.y, mean, covariance, fitted_model.error, tree.ntips
    )
    if not model_fit.converged:
        warnings.warn(
            "Regime model did not converge; inspect model_fit diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    frame = pd.DataFrame(
        {f"{fitted_model.name}_anc": means, f"{fitted_model.name}_anc_var": variances},
        index=range(tree.nnodes),
    )
    if inplace:
        for name in frame:
            tree.set_node_data(name, frame[name], inplace=True)
    return {"model_fit": model_fit, "data": frame}
