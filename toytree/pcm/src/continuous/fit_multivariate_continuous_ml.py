"""Joint Gaussian inference for complete, explicitly labeled continuous traits."""

import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, solve_triangular
from scipy.optimize import minimize

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import (
    cholesky,
    node_indices,
    validate_bounds,
)
from toytree.pcm.src._shared.aic_table import PCMModelResult
from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_bool,
    validate_feature_name,
    validate_positive_int,
)
from toytree.pcm.src.continuous._multivariate_gaussian import (
    GaussianTreeGeometry,
    condition_brownian,
    conditional_block,
    ou_covariance_blocks,
    positive_semidefinite,
    profile_block_mean,
    profile_brownian,
    profile_separable,
)
from toytree.pcm.src.discrete._ctmc_fit import (
    observation_fingerprint,
    select_rate_start,
)
from toytree.utils import ToytreeError

__all__ = [
    "PCMMultivariateContinuousMLFitResult",
    "fit_multivariate_continuous_ml",
    "infer_ancestral_states_multivariate_continuous_ml",
]


def _trait_frame(tree, data):
    """Require named columns and complete tips; align exact node identities."""
    if not isinstance(data, pd.DataFrame):
        if (
            isinstance(data, (list, tuple))
            and data
            and all(isinstance(i, str) for i in data)
        ):
            data = tree.get_node_data(list(data))
        else:
            raise ToytreeError(
                "data must be a labeled DataFrame or a sequence of trait feature names."
            )
    if not len(data.columns) or not data.columns.is_unique:
        raise ToytreeError("Trait columns must be nonempty and unique.")
    names = tuple(validate_feature_name(name) for name in data.columns)
    frame = data.copy()
    frame.index = node_indices(tree, frame.index)
    frame = frame.reindex(range(tree.nnodes))
    if frame.iloc[tree.ntips :].notna().any().any():
        raise ToytreeError(
            "Multivariate fitting requires tip-only observations; "
            "use root_states for a known root."
        )
    if np.iscomplexobj(frame.to_numpy()):
        raise ToytreeError("Continuous traits must be real numeric values.")
    try:
        y = frame.iloc[: tree.ntips].to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("Continuous traits must be numeric.") from exc
    if not np.isfinite(y).all():
        raise ToytreeError(
            "Complete finite tip traits are required; "
            "missing entries are not supported."
        )
    return names, y


def _root_vector(root, names):
    """Align named trait parameters; unnamed parameter vectors follow column order."""
    if root is None:
        return None
    if isinstance(root, Mapping):
        root = pd.Series(root)
    if isinstance(root, pd.Series):
        if not root.index.is_unique or set(root.index) != set(names):
            raise ToytreeError(
                "root_states labels must match the unique trait columns."
            )
        root = root.loc[list(names)]
    if np.iscomplexobj(root):
        raise ToytreeError("root_states must be real numeric values.")
    try:
        root = np.asarray(root, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "root_states must contain one finite value per trait."
        ) from exc
    if root.shape != (len(names),) or not np.isfinite(root).all():
        raise ToytreeError("root_states must contain one finite value per trait.")
    return root


def _error_blocks(tree, error_cov, names):
    """Align known independent-between-tip, possibly correlated-within-tip error."""
    blocks = np.zeros((tree.ntips, len(names), len(names)))
    if error_cov is None:
        return blocks
    if not isinstance(error_cov, Mapping):
        raise ToytreeError(
            "error_cov must map each tip identity to a covariance matrix."
        )
    indices = node_indices(tree, pd.Index(list(error_cov)))
    if set(indices) != set(range(tree.ntips)):
        raise ToytreeError(
            "error_cov must contain exactly one covariance for every tip."
        )
    for index, value in zip(indices, error_cov.values()):
        if isinstance(value, pd.DataFrame):
            if (
                not value.index.is_unique
                or not value.columns.is_unique
                or set(value.index) != set(names)
                or set(value.columns) != set(names)
            ):
                raise ToytreeError(
                    "error_cov matrix axes must match the unique trait columns."
                )
            value = value.loc[list(names), list(names)]
        blocks[index] = positive_semidefinite(value, len(names), "error_cov")
    return blocks


class MultivariateGaussianModel:
    """Aligned, scaled BM data with exact or block-Gaussian ML evaluation."""

    def __init__(
        self, tree, data, model, error_cov, root_states, selection, bounds_alpha
    ):
        self.geometry = GaussianTreeGeometry(tree)
        self.tree = tree
        if not isinstance(model, str) or model.upper() not in {"BM", "OU"}:
            raise ToytreeError("model must be BM or OU.")
        self.model = model.upper()
        self.bounds_alpha = validate_bounds(
            bounds_alpha, "bounds_alpha", nonnegative=True
        )
        if not isinstance(selection, str):
            raise ToytreeError("selection must be scalar or diagonal for OU.")
        if self.model == "BM" and (
            selection != "scalar" or self.bounds_alpha != (0.0, 20.0)
        ):
            raise ToytreeError(
                "selection and bounds_alpha are OU-only options; "
                "use their defaults for BM."
            )
        if not isinstance(selection, str) or selection not in {"scalar", "diagonal"}:
            raise ToytreeError("selection must be scalar or diagonal for OU.")
        self.selection = selection
        self.names, self.y = _trait_frame(tree, data)
        self.n, self.p = self.y.shape
        self.root_input = _root_vector(root_states, self.names)
        self.error = _error_blocks(tree, error_cov, self.names)
        if not np.any(self.geometry.time > 0):
            raise ToytreeError(
                "Positive branch duration is required "
                "to identify evolutionary diffusion."
            )
        self.time_scale = float(np.max(self.geometry.time))
        self.times = self.geometry.time / self.time_scale
        self.alpha_bounds = tuple(
            value * self.time_scale for value in self.bounds_alpha
        )
        if not np.isfinite(self.alpha_bounds).all():
            raise ToytreeError("Scaled alpha bounds overflow; rescale branch units.")
        self.nalpha = (
            (self.p if selection == "diagonal" else 1) if self.model == "OU" else 0
        )
        self.separable = not self.error.any() and self.selection == "scalar"
        self.origin = (
            self.y[0].copy() if self.root_input is None else self.root_input.copy()
        )
        with np.errstate(over="ignore", invalid="ignore"):
            centered = self.y - self.origin
        if not np.isfinite(centered).all():
            raise ToytreeError("Trait differences overflow; rescale trait units.")
        self.scales = np.maximum(
            np.max(np.abs(centered), axis=0),
            np.sqrt(np.max(np.diagonal(self.error, axis1=1, axis2=2), axis=0)),
        )
        self.scales[self.scales == 0] = 1.0
        self.z = centered / self.scales
        if self.separable and np.linalg.matrix_rank(self.z) < self.p:
            raise ToytreeError(
                "Trait residual scatter is rank deficient; reduce redundant traits, "
                "add informative observations, or supply a justified fixed root. "
                "No covariance regularization was added."
            )
        self.scaled_error = (
            self.error / self.scales[None, :, None] / self.scales[None, None, :]
        )
        self.kernel = self.geometry.kernel / self.time_scale
        self.jacobian = self.n * np.log(self.scales).sum()
        exact = ~np.any(self.error != 0.0, axis=(1, 2))
        # If exact observations leave a trait direction with no residual
        # variation, its diffusion can collapse while every noisy observation
        # retains a proper density. The likelihood is unbounded, not a valid
        # zero-diffusion ML fit. This gate covers the constant-mean/BM submodel;
        # other singular error patterns remain subject to covariance checks.
        if (
            self.error.any()
            and exact.any()
            and (
                self.root_input is None
                or self.model == "BM"
                or self.bounds_alpha[0] == 0.0
            )
        ):
            other_errors_positive = all(
                np.linalg.eigvalsh(block)[0] > 0 for block in self.scaled_error[~exact]
            )
            exact_traits = self.z[exact].copy()
            if self.root_input is None:
                exact_traits -= exact_traits[0]
            exact_scale = np.max(np.abs(exact_traits), axis=0)
            exact_scale[exact_scale == 0] = 1.0
            if (
                other_errors_positive
                and np.linalg.matrix_rank(exact_traits / exact_scale) < self.p
            ):
                raise ToytreeError(
                    "Exact-tip residual scatter is rank deficient while other tips "
                    "have positive measurement error; diffusion can collapse in an "
                    "unobserved direction and the likelihood is unbounded. Supply "
                    "more informative exact observations or justified error models."
                )
        self.fingerprint = observation_fingerprint(
            tree,
            np.concatenate([self.y.ravel(), self.error.ravel()]),
            [
                self.names,
                self.model,
                self.selection,
                self.bounds_alpha,
                None if self.root_input is None else self.root_input.tolist(),
            ],
        )

    def covariance(self, diffusion, alpha):
        """Return scaled tip covariance, including exactly the specified errors."""
        if self.model == "BM":
            covariance = np.kron(self.kernel, diffusion)
        else:
            covariance = ou_covariance_blocks(
                self.kernel,
                self.times[: self.n],
                self.times[: self.n],
                diffusion,
                alpha,
            )
        return covariance + block_diag(*self.scaled_error)

    def mean_weights(self, alpha):
        """Return all-node temporal mean weights in centered trait coordinates."""
        if self.root_input is None:
            return np.ones((self.tree.nnodes, self.p))
        return -np.expm1(-self.times[:, None] * alpha[None, :])

    def evaluate(self, diffusion=None, alpha=None):
        """Profile Gaussian means, and R when the scalar model is separable."""
        alpha = np.zeros(self.p) if alpha is None else np.asarray(alpha, dtype=float)
        if (
            alpha.shape != (self.p,)
            or not np.isfinite(alpha).all()
            or (alpha < 0).any()
        ):
            raise ToytreeError(
                "alpha must contain one finite nonnegative value per trait."
            )
        if self.model == "BM" and alpha.any():
            raise ToytreeError("BM requires zero attraction.")
        weights = self.mean_weights(alpha)[: self.n]
        if self.separable and diffusion is None:
            kernel = (
                self.kernel
                if self.model == "BM"
                else ou_covariance_blocks(
                    self.kernel,
                    self.times[: self.n],
                    self.times[: self.n],
                    np.ones((1, 1)),
                    alpha[:1],
                )
            )
            fit = profile_separable(self.z, kernel, weights[:, 0])
        else:
            diffusion = positive_semidefinite(diffusion, self.p, "diffusion")
            if not self.error.any():
                cholesky(diffusion)
            design = (weights[:, :, None] * np.eye(self.p)[None, :, :]).reshape(
                self.n * self.p, self.p
            )
            fit = profile_block_mean(
                self.z.ravel(),
                self.covariance(diffusion, alpha),
                design,
                np.zeros(self.n * self.p),
            )
            fit["diffusion"] = diffusion
        fit["log_likelihood"] -= self.jacobian
        fit["alpha"] = alpha
        fit["root"] = (
            fit["coefficient"] if self.root_input is None else np.zeros(self.p)
        )
        return fit

    def fit(self, nstarts, max_iter, seed):
        """Exactly profile noiseless BM or optimize its PSD diffusion with error."""
        nstarts = validate_positive_int(nstarts, "nstarts")
        max_iter = validate_positive_int(max_iter, "max_iter")
        rng = get_rng(seed)
        if self.model == "BM" and not self.error.any():
            fitted = profile_brownian(
                self.z,
                self.kernel,
                None if self.root_input is None else np.zeros(self.p),
            )
            fitted.update(
                alpha=np.zeros(self.p),
                coefficient=fitted["root"].copy(),
                rank=fitted["mean_rank"],
                condition=1.0,
                active=np.ones(self.p, dtype=bool),
            )
            fitted["log_likelihood"] -= self.jacobian
            diagnostic = dict(
                start="analytic",
                log_likelihood=fitted["log_likelihood"],
                converged=True,
                optimizer_message="exact matrix-normal ML profile",
                nit=0,
                nfev=1,
            )
            fitted.update(diagnostics=diagnostic, starts=pd.DataFrame([diagnostic]))
            return fitted
        rows, cols = np.tril_indices(self.p)
        nscale = 0 if self.separable else len(rows)
        bounds = (
            [(0.0, None) if i == j else (None, None) for i, j in zip(rows, cols)]
            if nscale
            else []
        )
        bounds += [self.alpha_bounds] * self.nalpha
        records, fits = [], []

        def unpack(vector):
            alpha = np.zeros(self.p)
            if self.nalpha:
                alpha = (
                    np.full(self.p, vector[-1])
                    if self.selection == "scalar"
                    else vector[nscale:].copy()
                )
            diffusion = None
            if nscale:
                lower = np.zeros((self.p, self.p))
                lower[rows, cols] = vector[:nscale]
                # Optimize on a smooth variance-like scale. R and alpha otherwise
                # form a narrow ridge as OU approaches stationary variance R/2a.
                # This is a reversible coordinate change, not a rate constraint.
                with np.errstate(over="ignore", invalid="ignore"):
                    lower = np.sqrt(1.0 + 2.0 * alpha)[:, None] * lower
                    diffusion = lower @ lower.T
            return diffusion, alpha

        def search(initial, fixed, label):
            free = [i for i in range(len(bounds)) if i not in fixed]
            initial = initial.copy()
            for index, value in fixed.items():
                initial[index] = value

            invalid_face = bool(
                nscale
                and (self.model == "BM" or self.selection == "scalar")
                and np.any(~np.any(self.error != 0.0, axis=(1, 2)))
                and any(
                    index in fixed and fixed[index] == 0.0
                    for index in np.flatnonzero(rows == cols)
                )
            )

            def evaluate(values):
                if invalid_face:
                    raise ToytreeError(
                        "Singular diffusion face with exact tip observations; "
                        "no proper Gaussian density."
                    )
                vector = initial.copy()
                vector[free] = values
                return self.evaluate(*unpack(vector)), vector

            def objective(values):
                try:
                    return -evaluate(values)[0]["log_likelihood"]
                except (ToytreeError, np.linalg.LinAlgError):
                    return np.inf

            if free and not invalid_face:
                with np.errstate(invalid="ignore", divide="ignore"):
                    result = minimize(
                        objective,
                        initial[free],
                        method="Powell",
                        bounds=[bounds[i] for i in free],
                        options={"maxiter": max_iter, "xtol": 1e-9, "ftol": 1e-11},
                    )
                values, success, message = result.x, result.success, str(result.message)
                nit, nfev = int(result.nit), int(result.nfev)
            else:
                values, success, message, nit, nfev = (
                    initial[free],
                    not invalid_face,
                    "analytic profile / fixed endpoint",
                    0,
                    1,
                )
            try:
                fit, vector = evaluate(values)
                likelihood = fit["log_likelihood"]
            except (ToytreeError, np.linalg.LinAlgError) as exc:
                fit, vector, likelihood, success, message = (
                    None,
                    initial,
                    -np.inf,
                    False,
                    str(exc),
                )
            records.append(
                dict(
                    start=label,
                    log_likelihood=likelihood,
                    converged=bool(success),
                    optimizer_message=message,
                    nit=nit,
                    nfev=nfev,
                    parameters=vector.tolist(),
                    R=None
                    if fit is None
                    else (
                        fit["diffusion"]
                        * self.scales[:, None]
                        * self.scales[None, :]
                        / self.time_scale
                    ).tolist(),
                    alpha=None
                    if fit is None
                    else (fit["alpha"] / self.time_scale).tolist(),
                )
            )
            fits.append(fit)

        # Positive R here is an initialization, never likelihood regularization.
        for index in range(nstarts):
            lower = np.eye(self.p) * 0.5
            if index and nscale:
                lower[rows, cols] += rng.normal(0.0, 0.35, len(rows))
                lower[np.diag_indices(self.p)] = np.exp(rng.normal(-0.7, 0.6, self.p))
            initial = lower[rows, cols] if nscale else np.empty(0)
            if self.nalpha:
                attraction = np.full(self.nalpha, [0.1, 1.0, 3.0][index % 3])
                if index and self.selection == "diagonal":
                    attraction *= np.exp(rng.normal(0.0, 0.7, self.nalpha))
                initial = np.r_[initial, np.clip(attraction, *self.alpha_bounds)]
            search(initial, {}, index)
        best = np.array(select_rate_start(records)["parameters"])
        if self.nalpha:
            for axis in range(self.nalpha):
                for endpoint in self.alpha_bounds:
                    label = (
                        f"alpha={endpoint / self.time_scale:g}"
                        if self.selection == "scalar"
                        else f"alpha[{axis}]={endpoint / self.time_scale:g}"
                    )
                    search(best, {nscale + axis: endpoint}, label)
            if self.nalpha > 1:
                for endpoint in self.alpha_bounds:
                    search(
                        best,
                        dict.fromkeys(range(nscale, nscale + self.nalpha), endpoint),
                        f"all alpha={endpoint / self.time_scale:g}",
                    )
        if nscale and self.error.any():
            for index in np.flatnonzero(rows == cols):
                search(best, {index: 0.0}, f"cholesky[{rows[index]}]=0")
            search(best, dict.fromkeys(range(nscale), 0.0), "zero diffusion")
        selected = select_rate_start(records)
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
        fit = fits[next(i for i, item in enumerate(records) if item is selected)]
        if fit is None:
            raise ToytreeError(
                "No finite multivariate fit: " + selected["optimizer_message"]
            )
        fit.update(diagnostics=selected, starts=pd.DataFrame(records))
        return fit

    def condition(self, diffusion, root, alpha=None, optimum=None):
        """Return conditional node blocks, never an all-ancestral-pair covariance."""
        if self.model == "BM" and not self.error.any():
            return condition_brownian(self.y, self.geometry, diffusion, root)
        alpha = (
            np.zeros(self.p) if alpha is None else np.asarray(alpha) * self.time_scale
        )
        r = diffusion / self.scales[:, None] / self.scales[None, :] * self.time_scale
        factor = cholesky(self.covariance(r, alpha))
        if self.model == "BM" or self.root_input is None:
            prior = np.broadcast_to(
                (root - self.origin) / self.scales, (self.tree.nnodes, self.p)
            )
        else:
            # Inactive optimum columns at alpha=0 contribute exactly zero.
            coefficient = np.zeros(self.p)
            active = alpha > 0
            coefficient[active] = (
                np.asarray(optimum)[active] - self.origin[active]
            ) / self.scales[active]
            prior = self.mean_weights(alpha) * coefficient
        residual = solve_triangular(
            factor, (self.z - prior[: self.n]).ravel(), lower=True
        )
        means = np.empty((self.tree.nnodes, self.p))
        blocks = np.zeros((self.tree.nnodes, self.p, self.p))
        for index in range(self.tree.nnodes):
            if index < self.n and not self.error[index].any():
                means[index] = self.y[index]
                continue
            t = self.times[index]
            if self.model == "BM":
                variance = t * r
                cross = np.kron(
                    self.geometry.shared_time(index)[None, :] / self.time_scale, r
                )
            else:
                variance = ou_covariance_blocks(np.array([[t]]), [t], [t], r, alpha)
                cross = ou_covariance_blocks(
                    self.geometry.shared_time(index)[None, :] / self.time_scale,
                    [t],
                    self.times[: self.n],
                    r,
                    alpha,
                )
            shift, block = conditional_block(variance, cross, factor, residual)
            means[index] = self.origin + (prior[index] + shift) * self.scales
            blocks[index] = block * self.scales[:, None] * self.scales[None, :]
            if index < self.n:
                exact = np.diag(self.error[index]) == 0
                means[index, exact] = self.y[index, exact]
                blocks[index, exact, :] = 0.0
                blocks[index, :, exact] = 0.0
        means[-1] = root
        return means, blocks


@dataclass(repr=False)
class PCMMultivariateContinuousMLFitResult(PCMModelResult):
    """Joint diffusion estimates and diagnostics in original trait/time units.

    R has squared/cross-trait units per branch-time unit; correlation describes
    evolutionary increments, not the raw tip correlation. Root values are fixed
    or fitted plug-in parameters. Covariance rank and boundary diagnostics are
    assessed after trait scaling. Optimizer starts retain original-unit R and
    alpha as well as internal numerical coordinates in parameters. No parameter
    SEs or root uncertainty are
    implied by convergence. ``nparams`` retains nominal covariance parameters at
    a PSD boundary. ``nobs`` counts tips, not independent trait components.
    """

    process_model: str
    trait_names: tuple
    nobs: int
    R: pd.DataFrame
    A: pd.DataFrame
    correlation: pd.DataFrame
    root_states: pd.Series
    optimum_states: pd.Series
    root_states_input: object
    selection: str
    bounds_alpha: tuple
    converged: bool
    optimizer_message: str
    optimizer_nit: int
    optimizer_nfev: int
    optimizer_starts: pd.DataFrame
    boundary: bool
    diffusion_rank: int
    mean_design_rank: int
    mean_design_condition: float
    data_fingerprint: str = field(repr=False)

    @property
    def simulation_params(self):
        """Return R for BM, or (R, A) for the existing multivariate simulator."""
        return (
            self.R.to_numpy().copy()
            if self.process_model == "BM"
            else (self.R.to_numpy().copy(), self.A.to_numpy().copy())
        )

    @property
    def simulation_optimum(self):
        """Return identified OU optima; reject inactive zero-attraction values."""
        if self.process_model == "BM":
            return None
        if self.optimum_states.isna().any():
            raise ToytreeError(
                "Some OU optima are unidentified at zero attraction; "
                "specify them explicitly for simulation."
            )
        return self.optimum_states.to_numpy().copy()

    def __repr__(self):
        """Summarize model size, likelihood and convergence diagnostics."""
        return (
            f"PCMMultivariateContinuousMLFitResult(model={self.model!r}, "
            f"ntraits={len(self.trait_names)}, "
            f"log_likelihood={self.log_likelihood:.6g}, "
            f"converged={self.converged}, boundary={self.boundary})"
        )


def _fit_multivariate(model, nstarts, max_iter, seed):
    fit = model.fit(nstarts, max_iter, seed)
    diffusion = (
        fit["diffusion"]
        * model.scales[:, None]
        * model.scales[None, :]
        / model.time_scale
    )
    root = model.origin + fit["root"] * model.scales
    if not np.isfinite(diffusion).all() or not np.isfinite(root).all():
        raise ToytreeError("Fitted parameters overflow; rescale units.")
    variance = np.diag(diffusion)
    sd = np.sqrt(variance)
    correlation = np.full_like(diffusion, np.nan)
    positive = sd > 0
    correlation[np.ix_(positive, positive)] = (
        diffusion[np.ix_(positive, positive)] / sd[positive, None] / sd[None, positive]
    )
    values = np.linalg.eigvalsh(fit["diffusion"])
    rank = int(np.linalg.matrix_rank(fit["diffusion"]))
    diagnostic = fit["diagnostics"]
    names = pd.Index(model.names, name="trait")
    alpha = fit["alpha"] / model.time_scale
    optimum = np.full(model.p, np.nan)
    if model.model == "OU":
        optimum[fit["active"]] = (
            model.origin[fit["active"]]
            + fit["coefficient"][fit["active"]] * model.scales[fit["active"]]
        )
    alpha_boundary = model.model == "OU" and any(
        np.isclose(value, endpoint, rtol=0, atol=1e-7 / model.time_scale)
        for value in alpha
        for endpoint in model.bounds_alpha
    )
    return PCMMultivariateContinuousMLFitResult(
        model=f"multivariate {model.model}"
        + (f" ({model.selection})" if model.model == "OU" else ""),
        log_likelihood=fit["log_likelihood"],
        nparams=model.p * (model.p + 1) // 2
        + model.nalpha
        + model.p * int(model.root_input is None or model.model == "OU"),
        process_model=model.model,
        trait_names=model.names,
        nobs=model.n,
        R=pd.DataFrame(diffusion, index=names, columns=names),
        A=pd.DataFrame(np.diag(alpha), index=names, columns=names),
        correlation=pd.DataFrame(correlation, index=names, columns=names),
        root_states=pd.Series(root, index=names),
        optimum_states=pd.Series(optimum, index=names),
        root_states_input=None if model.root_input is None else tuple(model.root_input),
        selection=model.selection,
        bounds_alpha=model.bounds_alpha,
        converged=diagnostic["converged"],
        optimizer_message=diagnostic["optimizer_message"],
        optimizer_nit=diagnostic["nit"],
        optimizer_nfev=int(fit["starts"].nfev.sum()),
        optimizer_starts=fit["starts"],
        boundary=bool(
            alpha_boundary or values[0] <= 1e-7 * max(values[-1], np.finfo(float).tiny)
        ),
        diffusion_rank=rank,
        mean_design_rank=fit["rank"],
        mean_design_condition=fit["condition"],
        data_fingerprint=model.fingerprint,
    )


@add_subpackage_method(PhyloCompAPI)
def fit_multivariate_continuous_ml(
    tree,
    data,
    model="BM",
    *,
    error_cov=None,
    root_states=None,
    selection="scalar",
    bounds_alpha=(0.0, 20.0),
    nstarts=10,
    max_iter=1000,
    seed=None,
):
    """Fit the exact Gaussian likelihood of jointly evolving continuous traits.

    Parameters
    ----------
    tree : ToyTree
        Finite nonnegative branch durations, in original time units. Zero edges
        remain exact. Singular observed covariance raises without added jitter.
    data : pandas.DataFrame or sequence of str
        Complete numeric tip traits with unique feature-name columns, or names
        of tip features. Rows align by exact node identity (name, idx, or Node),
        never by row order. Duplicate aliases, missing tips and nonmissing
        internal observations raise. Trait order follows the supplied columns.
    model : {"BM", "OU"}
        BM has joint Brownian diffusion and a fixed or fitted root vector.
        OU has scalar or diagonal attraction and an optimum vector. Without
        known error, BM and scalar OU profile R analytically with the number-
        of-tips divisor; scalar OU numerically optimizes alpha. Diagonal OU
        jointly optimizes diffusion and trait-specific attraction. The objective
        is the exact joint tip
        Gaussian likelihood under the stated deterministic-root convention.
    error_cov : mapping or None
        Known per-tip p-by-p measurement covariance, independent between tips.
        Supply exactly every tip by identity. Labeled DataFrames align both axes
        to trait names; numeric matrices follow data column order. Matrices must
        be finite symmetric PSD, in squared/cross-trait units (not SDs).
        With error, the block Gaussian likelihood is numerically optimized over
        PSD diffusion, including zero/low-rank boundaries. Without error,
        singular residual scatter raises; no covariance regularization is used.
        Mixed exact/noisy observations can yield an unbounded likelihood when
        exact-tip scatter leaves a diffusion direction unconstrained; diagnosed
        cases raise instead of reporting a spurious finite boundary optimum.
    root_states : vector, labeled Series, mapping, or None
        Fixed root values in trait units. None estimates a BM GLS mean or
        conditions OU at its fitted optimum vector. Named vectors align by
        trait name; numeric vectors follow column order. The root has zero
        process variance; a stationary random root is not assumed. For fixed
        OU roots, each optimum becomes inactive at exactly zero attraction.
    selection : {"scalar", "diagonal"}
        Scalar OU uses shared nonnegative attraction, A=alpha*I; diagonal OU
        estimates a nonnegative attraction for each trait. Both estimate a full
        symmetric diffusion matrix. BM requires "scalar". General nonsymmetric
        selection matrices are supported by the simulator, not by this fitter.
    bounds_alpha : pair, default=(0.0, 20.0)
        Finite ordered nonnegative OU bounds in inverse branch-time units.
        Each alpha endpoint face is optimized explicitly, as are the joint
        all-lower/all-upper faces for diagonal OU. Other intersections are
        accessible to the bounded optimizer but are not exhaustively enumerated.
        Zero is the BM covariance boundary; with a fixed root, the corresponding
        optimum is inactive.
        Rescale these bounds inversely when changing time units. BM requires
        the default pair and does not estimate alpha.
    nstarts : int, default=10
        Positive number of covariance optimizer starts. No-error BM is analytic.
        Known-error fits also evaluate Cholesky diagonal-zero faces and R=0.
    max_iter : int, default=1000
        Positive iteration limit per optimization. Failed candidates are retained.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Random starts use the simulation RNG contract. A Generator advances
        when starts are drawn; the analytic fit needs no random draws.

    Returns
    -------
    PCMMultivariateContinuousMLFitResult
        Labeled R, increment correlations, root, nominal parameter count and
        optimizer starts/convergence. Diffusion units are trait products/time.
        Boundary flags eigenvalues <=1e-7 of the largest after trait scaling;
        diffusion_rank uses numerical matrix rank. Zero-variance correlations
        are NaN. OU optimum_states reports inactive optima as NaN, while A
        gives attraction rates in inverse-time units. Very weak positive
        attraction can imply huge, weakly identified optima. Nominal parameter
        counts retain boundary parameters. Convergence does not establish
        identifiability or parameter uncertainty. ASR is conditional on the fit.
    """
    fitted_model = MultivariateGaussianModel(
        tree, data, model, error_cov, root_states, selection, bounds_alpha
    )
    return _fit_multivariate(fitted_model, nstarts, max_iter, seed)


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_multivariate_continuous_ml(
    tree,
    data,
    model="BM",
    *,
    error_cov=None,
    root_states=None,
    selection="scalar",
    bounds_alpha=(0.0, 20.0),
    nstarts=10,
    max_iter=1000,
    seed=None,
    model_fit=None,
    inplace=False,
):
    """Condition joint ancestral traits and their within-node covariance.

    Parameters
    ----------
    tree, data :
        Tree with original nonnegative branch durations and complete labeled
        tip observations, as in ``fit_multivariate_continuous_ml``. Missing
        entries and nonmissing internal observations are not supported.
    model, error_cov, root_states, selection, bounds_alpha : optional
        Fitter configuration: BM or scalar/diagonal OU, known per-tip error covariance
        in squared/cross-trait units, fixed root or root at the fitted OU
        optimum, scalar/diagonal attraction and inverse-time bounds. See the fitter
        for alignment, deterministic-root and covariance assumptions.
    nstarts, max_iter, seed : optional
        Fitter controls, ignored with model_fit. Restarts use the simulator RNG.
    model_fit : PCMMultivariateContinuousMLFitResult or None
        Reuse fitted parameters without optimization. Default-valued options
        defer to this fit; explicit conflicting nondefault settings raise.
        Supply original error_cov again. Tree, traits, trait order, error and
        root convention are verified by an aligned evidence fingerprint.
    inplace : bool, default=False
        Also add reconstruction columns to the input tree as node features.

    Returns
    -------
    dict
        ``model_fit``, node-indexed ``data`` containing each ``{trait}_anc``
        and ``{trait}_anc_var``, and ``node_covariance`` mapping node idx to a
        labeled p-by-p conditional covariance. Means are in trait units and
        covariances in trait-product units. Root and exact tip uncertainty are
        zero; latent noisy tips can retain uncertainty. All moments condition on
        estimated parameters, excluding their estimation uncertainty. For
        complete error-free BM and scalar OU, R cancels from ancestral means
        at fixed attraction, but determines joint uncertainty. Known error or
        diagonal attraction can make means depend on cross-trait R.
    """
    inplace = validate_bool(inplace, "inplace")
    if model_fit is not None:
        if not isinstance(model_fit, PCMMultivariateContinuousMLFitResult):
            raise ToytreeError(
                "model_fit must be a PCMMultivariateContinuousMLFitResult."
            )
        entered_root = _root_vector(root_states, model_fit.trait_names)
        entered_bounds = validate_bounds(bounds_alpha, "bounds_alpha", nonnegative=True)
        if (
            not isinstance(model, str)
            or model.upper() not in {"BM", "OU"}
            or (model.upper() != "BM" and model.upper() != model_fit.process_model)
            or (selection != "scalar" and selection != model_fit.selection)
            or (
                entered_bounds != (0.0, 20.0)
                and entered_bounds != model_fit.bounds_alpha
            )
            or (
                entered_root is not None
                and (
                    model_fit.root_states_input is None
                    or not np.array_equal(entered_root, model_fit.root_states_input)
                )
            )
        ):
            raise ToytreeError("model_fit conflicts with the requested configuration.")
        model, selection, bounds_alpha, root_states = (
            model_fit.process_model,
            model_fit.selection,
            model_fit.bounds_alpha,
            model_fit.root_states_input,
        )
    fitted_model = MultivariateGaussianModel(
        tree, data, model, error_cov, root_states, selection, bounds_alpha
    )
    if model_fit is None:
        model_fit = _fit_multivariate(fitted_model, nstarts, max_iter, seed)
    if fitted_model.fingerprint != model_fit.data_fingerprint:
        raise ToytreeError(
            "model_fit tree, trait order, observations or errors do not match."
        )
    means, blocks = fitted_model.condition(
        model_fit.R.to_numpy(),
        model_fit.root_states.to_numpy(),
        np.diag(model_fit.A),
        model_fit.optimum_states.to_numpy(),
    )
    if not model_fit.converged:
        warnings.warn(
            "Multivariate fit did not converge; inspect model_fit diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    columns = {}
    for index, name in enumerate(fitted_model.names):
        columns[f"{name}_anc"] = means[:, index]
        columns[f"{name}_anc_var"] = blocks[:, index, index]
    frame = pd.DataFrame(columns, index=range(tree.nnodes))
    if inplace:
        for name in frame:
            tree.set_node_data(name, frame[name], inplace=True)
    return dict(
        model_fit=model_fit,
        data=frame,
        node_covariance={
            index: pd.DataFrame(
                block, index=fitted_model.names, columns=fitted_model.names
            )
            for index, block in enumerate(blocks)
        },
    )
