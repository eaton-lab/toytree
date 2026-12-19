"""Hierarchical multivariate PGLS for independent, noisy assay specimens."""

import hashlib
import json
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._bayesian_nuts import sample_nuts, summarize_coordinates
from toytree.pcm.src._shared._mcmc_diagnostics import chain_diagnostics
from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_finite_float,
    validate_positive_int,
)
from toytree.pcm.src.regression._pgls_gaussian import (
    covariance_kernel,
    lambda_settings,
)
from toytree.pcm.src.regression._pgls_hierarchical_data import prepare_assays, spd
from toytree.pcm.src.regression._pgls_hierarchical_model import (
    HierarchicalAdapter,
    population_condition,
)
from toytree.utils import ToytreeError

__all__ = ["pgls_hierarchical", "PCMPGLSHierarchicalResult"]


def _summarize(values, names, level):
    if not np.isfinite(level) or not 0 < level < 1:
        raise ToytreeError("level must lie between zero and one.")
    values = values.reshape(-1, len(names))
    return pd.DataFrame(
        dict(
            mean=values.mean(0),
            sd=values.std(0, ddof=1),
            median=np.median(values, axis=0),
            lower=np.quantile(values, (1 - level) / 2, axis=0),
            upper=np.quantile(values, (1 + level) / 2, axis=0),
        ),
        index=names,
    )


@dataclass
class PCMPGLSHierarchicalResult:
    """Posterior arrays preserve chain/draw axes; public draws use original units.

    ``complete`` records execution. ``converged`` gates sampler diagnostics and
    derived free coefficients/covariances; neither guarantees calibration or
    scientific identification. Summaries require complete chains and report
    convergence separately. Population prediction conditions on all supplied
    assays, including phylogenetic cross-covariance for entirely withheld tips.
    """

    draws: dict = field(repr=False)
    standardized_draws: dict = field(repr=False)
    sampler: object = field(repr=False)
    diagnostics: pd.DataFrame = field(repr=False)
    priors: dict
    model_spec: dict
    _data: object = field(repr=False)
    latent_diagnostics: object = field(default=None, repr=False)

    @property
    def complete(self):
        """Whether every requested chain completed."""
        return self.sampler.complete

    @property
    def converged(self):
        """Whether sampler and derived-parameter diagnostic gates pass."""
        return self.sampler.converged and bool(
            (self.diagnostics.rhat <= 1.01).all()
            and (self.diagnostics.ess_bulk >= 400).all()
            and (self.diagnostics.ess_tail >= 400).all()
        )

    @property
    def retained_tips(self):
        """Tree tip order, including wholly unobserved tips."""
        return self._data.tips

    @property
    def unobserved_tips(self):
        """Tips with no supplied observations in any assay."""
        return self._data.unobserved_tips

    @property
    def observation_counts(self):
        """Number of finite specimen measurements per species and trait."""
        return self._data.counts.copy()

    @property
    def measurement_masks(self):
        """Labeled finite-measurement masks for every supplied assay row."""
        return {k: v.copy() for k, v in self._data.masks.items()}

    @property
    def design_columns(self):
        """Fixed design columns followed by affine latent predictors."""
        return self._data.columns

    def _require_complete(self):
        if not self.complete:
            raise ToytreeError(
                "Incomplete chains: inference is withheld; inspect sampler.chains."
            )

    def coefficient_summary(self, level=0.95):
        """Marginal credible intervals in original response/predictor units."""
        self._require_complete()
        names = pd.MultiIndex.from_product(
            [self.design_columns, self._data.responses], names=["predictor", "response"]
        )
        return _summarize(self.draws["beta"], names, level)

    def joint_sign_probability(self, predictor, signs):
        """Posterior probability of a named joint coefficient sign event.

        ``signs`` maps response labels to +1 or -1. This is a posterior event,
        not a p-value or a multiple-testing correction. Diagnostics refer to
        the binary event trace; a constant trace cannot establish tail accuracy.
        """
        self._require_complete()
        if (
            predictor not in self.design_columns
            or not isinstance(signs, dict)
            or not signs
        ):
            raise ToytreeError(
                "Supply one design column and a nonempty response-to-sign mapping."
            )
        if set(signs) - set(self._data.responses) or any(
            isinstance(s, bool) or s not in (-1, 1) for s in signs.values()
        ):
            raise ToytreeError("Sign values must be +1/-1 for named responses.")
        event = np.ones(self.draws["beta"].shape[:2], bool)
        for response, sign in signs.items():
            event &= (
                sign
                * self.draws["beta"][
                    :,
                    :,
                    self.design_columns.index(predictor),
                    self._data.responses.index(response),
                ]
                > 0
            )
        diagnostics = chain_diagnostics(event.astype(float))
        return dict(
            probability=float(event.mean()),
            diagnostics=diagnostics,
            constant_trace=bool(np.all(event == event.flat[0])),
            converged=self.converged,
        )

    def _parameters(self, chain, draw):
        result = {
            k: v[chain, draw]
            for k, v in self.standardized_draws.items()
            if k != "within_cov"
        }
        result["within_cov"] = {
            k: v[chain, draw] for k, v in self.standardized_draws["within_cov"].items()
        }
        return result

    def population_draws(self, n=100, seed=None):
        """Joint conditional population states in original units at every tree tip.

        Draws include posterior uncertainty in the measured species and missing
        assays. A wholly unobserved tip uses its tree placement and fixed
        covariates. This is valid held-out conditioning only if its observations
        and any preprocessing were excluded from fitting. It is not a new
        independent evolutionary realization of the observed species.
        """
        self._require_complete()
        n = validate_positive_int(n, "n")
        rng = get_rng(seed)
        shape = self.draws["beta"].shape[:2]
        values = []
        for idx in rng.integers(np.prod(shape), size=n):
            chain, draw = np.unravel_index(idx, shape)
            state = population_condition(
                self._data,
                self._parameters(chain, draw),
                self.model_spec["predictor_lambda"],
                rng,
            )
            values.append((state * self._data.scale + self._data.center).ravel())
        columns = pd.MultiIndex.from_product(
            [self.retained_tips, self._data.traits], names=["species", "trait"]
        )
        return pd.DataFrame(values, columns=columns)

    def population_summary(self, level=0.95, seed=None):
        """Latent population intervals from one conditional draw per posterior draw.

        Retains chain identities to diagnose these derived states. Includes
        both conditional latent uncertainty and parameter uncertainty. Sets
        ``latent_diagnostics``; inspect it alongside the parameter diagnostics.
        """
        self._require_complete()
        rng = get_rng(seed)
        shape = self.draws["beta"].shape[:2]
        values = np.empty((*shape, len(self.retained_tips), len(self._data.traits)))
        for chain, draw in np.ndindex(shape):
            state = population_condition(
                self._data,
                self._parameters(chain, draw),
                self.model_spec["predictor_lambda"],
                rng,
            )
            values[chain, draw] = state * self._data.scale + self._data.center
        self.latent_diagnostics = summarize_coordinates({"population": values})
        names = pd.MultiIndex.from_product(
            [self.retained_tips, self._data.traits], names=["species", "trait"]
        )
        return _summarize(values, names, level)

    def plant_predictive(self, assay, n=100, seed=None):
        """One new independent specimen per tip per draw for a named assay.

        Requires the replicate variance model; supplied mean-error blocks do
        not identify new-plant variability. Assays are never linked by a shared
        individual effect. Biological covariance within the selected assay is
        retained. Columns identify species and that assay's measured traits.
        """
        self._require_complete()
        if self._data.mode != "replicate":
            raise ToytreeError(
                "New-plant prediction requires estimated replicate variance."
            )
        if assay not in self._data.assays:
            raise ToytreeError("Unknown assay.")
        n = validate_positive_int(n, "n")
        rng, values = get_rng(seed), []
        shape = self.draws["beta"].shape[:2]
        spec = self._data.assays[assay]
        inds = spec["indices"]
        for idx in rng.integers(np.prod(shape), size=n):
            chain, draw = np.unravel_index(idx, shape)
            out = self._parameters(chain, draw)
            state = population_condition(
                self._data, out, self.model_spec["predictor_lambda"], rng
            )[:, inds]
            noise = np.einsum(
                "nij,nj->ni",
                np.linalg.cholesky(out["within_cov"][assay]),
                rng.normal(size=state.shape),
            )
            values.append(
                (
                    (state + noise) * self._data.scale[inds] + self._data.center[inds]
                ).ravel()
            )
        names = pd.MultiIndex.from_product(
            [self.retained_tips, spec["traits"]], names=["species", "trait"]
        )
        return pd.DataFrame(values, columns=names)

    def __repr__(self):
        """Report observation mode and execution/diagnostic status."""
        return (
            f"PCMPGLSHierarchicalResult(ntips={len(self.retained_tips)}, "
            f"mode={self._data.mode!r}, complete={self.complete}, "
            f"converged={self.converged})"
        )


def _prepare_adapter(
    tree,
    responses,
    predictors,
    observations,
    assay_spec,
    covariates,
    formula,
    error_cov,
    standardization,
    lambda_,
    lambda_bounds,
    predictor_lambda,
    priors,
    fixed,
):
    """Shared observation, prior and kernel validation for both backends."""
    data = prepare_assays(
        tree,
        responses,
        predictors,
        observations,
        assay_spec,
        covariates,
        formula,
        error_cov,
        standardization,
    )
    lambda_, bounds = lambda_settings(lambda_, lambda_bounds)
    predictor_lambda = validate_finite_float(predictor_lambda, "predictor_lambda")
    if not 0 <= predictor_lambda <= 1:
        raise ToytreeError("predictor_lambda must lie in [0,1].")
    try:
        np.linalg.cholesky(covariance_kernel(data.kernel, predictor_lambda))
        # Validate the response support endpoint to avoid singular boundary kernels.
        np.linalg.cholesky(
            covariance_kernel(
                data.kernel, lambda_ if lambda_ is not None else bounds[1]
            )
        )
    except np.linalg.LinAlgError as exc:
        raise ToytreeError(
            "Chosen phylogenetic kernels must be positive definite; no jitter is added."
        ) from exc
    prior = dict(
        beta_scale=1.5,
        mean_scale=1.5,
        predictor_scale=1.0,
        residual_scale=1.0,
        within_scale=0.5,
        lkj_eta=2.0,
    )
    if priors is not None:
        if not isinstance(priors, dict) or set(priors) - set(prior):
            raise ToytreeError("Unknown prior settings.")
        prior.update(priors)
    for k, value in prior.items():
        prior[k] = validate_finite_float(value, k)
        if prior[k] <= 0:
            raise ToytreeError("Prior scales/concentration must be positive.")
    if fixed is not None and not isinstance(fixed, dict):
        raise ToytreeError("fixed must be a parameter mapping.")
    fixed = {} if fixed is None else fixed.copy()
    if not isinstance(fixed, dict) or set(fixed) - {
        "beta",
        "predictor_mean",
        "predictor_cov",
        "residual_cov",
    }:
        raise ToytreeError("Unknown fixed parameters.")
    for key, shape in [
        ("beta", (len(data.columns), len(data.responses))),
        ("predictor_mean", (len(data.predictors),)),
    ]:
        if key in fixed:
            if np.iscomplexobj(fixed[key]):
                raise ToytreeError(f"Fixed {key} must be real.")
            if isinstance(fixed[key], pd.DataFrame) and key == "beta":
                frame = fixed[key]
                if (
                    not frame.index.is_unique
                    or not frame.columns.is_unique
                    or set(frame.index) != set(data.columns)
                    or set(frame.columns) != set(data.responses)
                ):
                    raise ToytreeError(
                        "Fixed beta labels must match design and responses."
                    )
                fixed[key] = frame.loc[list(data.columns), list(data.responses)]
            value = np.asarray(fixed[key], float)
            if value.shape != shape or not np.isfinite(value).all():
                raise ToytreeError(f"Fixed {key} has an invalid shape or values.")
            fixed[key] = value.copy()
    for key, names in [
        ("predictor_cov", data.predictors),
        ("residual_cov", data.responses),
    ]:
        if key in fixed:
            fixed[key] = spd(fixed[key], names, key)
    adapter = HierarchicalAdapter(data, prior, fixed, lambda_, bounds, predictor_lambda)
    return adapter


@add_subpackage_method(PhyloCompAPI)
def pgls_hierarchical(
    tree,
    responses,
    predictors,
    observations,
    *,
    assay_spec,
    covariates=None,
    formula="~1",
    error_cov=None,
    standardization=None,
    lambda_=None,
    lambda_bounds=(0.0, 1.0),
    predictor_lambda=1.0,
    priors=None,
    fixed=None,
    num_chains=4,
    num_samples=1000,
    warmup_steps=500,
    seed=None,
    target_accept_prob=0.9,
    max_tree_depth=8,
    full_mass=False,
    max_seconds=None,
):
    """Fit affine multivariate PGLS with uncertain population means using NUTS.

    Model
    -----
    Z has a phylogenetic Gaussian distribution with unknown mean and covariance;
    Y = F alpha + Z B + U with U independent of Z. A normalized BM predictor
    kernel is fixed (``predictor_lambda`` permits a fixed sensitivity value).
    U has one shared Pagel-lambda kernel and a full response covariance. There
    is no independently estimated between-species nugget. Gaussian population
    states are marginalized analytically, including masked measurements.

    Parameters
    ----------
    responses, predictors : sequences of unique labels
        Low-dimensional continuous traits. Predictors enter linearly, appended
        to the fixed design. Latent interactions/nonlinear transforms are not
        supported. Each trait must belong to exactly one assay.
    observations : mapping of assay name to DataFrame
        Wide specimen tables with string ``species`` and ``sample`` columns
        and numeric trait columns. IDs are unique WITHIN each assay. Assays
        are independent specimens, even when their ID strings coincide.
        Pairing is only represented by measurements sharing one row in one
        assay. Explicit NaN values are masked, not interpreted as zeros.
    assay_spec : mapping
        Example: {'RNA': {'traits': ['TF', 'module'], 'covariance': 'correlated',
        'pooling': 0.35}, 'chemistry': {'traits': ['pigment']}}.
        Covariance defaults to 'diagonal'. 'correlated' estimates one LKJ
        correlation shared across species. Biological SD at species i is
        global_sd * exp(pooling * eta_i), eta_i ~ Normal(0,1). The fixed pooling
        value is the log-SD dispersion (default .35), not an estimated
        hyperparameter; zero gives complete pooling. Sensitivity is essential
        with three specimens. Variance is biological plus measurement noise
        inseparable at the specimen level. Replicates reduce mean uncertainty,
        not the number of phylogenetic tips.
    covariates, formula : DataFrame, RHS-only string
        Fully observed species covariates indexed by ALL tips, including
        withheld tips. Default '~1'. An intercept is required. Patsy categorical
        fixed covariates are allowed. Do not put latent traits in this table.
        These covariates affect the response mean; the predictor process has
        a constant mean rather than a separate covariate regression.
    error_cov : mapping or None
        None fits biological variance from replicates. Otherwise each assay
        maps EVERY supplied sample ID to a labeled SPD covariance DataFrame
        for that row (typically a species mean); these covariances are treated
        as known. There is no additional estimated within-population variance
        in this route. Zero/singular error blocks are not supported; use small
        positive uncertainty explicitly for limit comparisons.
    standardization : mapping or None
        Optional {trait: (center, scale)} for EVERY latent trait, chosen before
        fitting. All priors/fixed parameters use these standardized units.
        No automatic data-dependent scaling is done; None means identity.
        Public coefficient/covariance and population outputs are transformed
        back to original units. Fixed nuisance design columns are not scaled.
    priors : mapping or None
        Proper zero-mean Normal coefficient SD beta_scale=1.5, predictor mean
        SD mean_scale=1.5; HalfNormal predictor_scale=residual_scale=1 and
        within_scale=.5; LKJ correlation concentration lkj_eta=2. Positive
        scalar overrides only. Default priors assume approximately standardized
        traits and nuisance covariates. Empirical scaling is a plug-in choice,
        not uncertainty propagation. All resolved settings are retained.
    fixed : mapping or None
        Optional fixed beta (design columns x responses), predictor_mean,
        predictor_cov or residual_cov, in standardized model units. Primarily
        for matched reference calculations/sensitivity. Covariances must be
        SPD. Priors do not apply to fixed quantities. DataFrames for covariance
        are aligned by trait; numeric arrays use declared order.
    lambda_, lambda_bounds, predictor_lambda
        Response lambda fixed or sampled with a uniform prior on explicit
        bounds within [0,1]. Predictor lambda is fixed in [0,1]. Both resulting
        kernels must be SPD; no hidden jitter or branch flooring is applied.
    num_chains, num_samples, warmup_steps, seed, target_accept_prob,
    max_tree_depth, full_mass, max_seconds
        Existing optional Pyro CPU/float64 NUTS runner controls. At least two
        chains and 20 draws each. Failed chains retain prefixes and withhold
        inference. Sampling is dense and intended for tens of species and a
        small number of traits (at most 800 compressed scalar observations).

    Returns
    -------
    PCMPGLSHierarchicalResult
        Named coefficient summaries, joint sign probabilities, conditional
        latent population and new-plant predictions, masking/count metadata,
        priors, model fingerprint and convergence diagnostics. Entirely
        unobserved tips remain in the tree for conditional predictions.

    Notes
    -----
    This initial implementation is experimental. Numerical reference checks
    do not establish calibration for every unknown-variance or missing-data
    regime; inspect diagnostics and assess prior/pooling sensitivity.

    Associations are among sampled population means. One population per species
    cannot separate population and species effects. Summary error estimates,
    fixed module weights, and chosen scaling are not learned by this model.
    Censoring, raw RNA counts, unmatched gene identities, and high-dimensional
    factor/network inference are outside this likelihood. Posterior sign
    probabilities are not frequentist significance tests.
    """
    adapter = _prepare_adapter(
        tree,
        responses,
        predictors,
        observations,
        assay_spec,
        covariates,
        formula,
        error_cov,
        standardization,
        lambda_,
        lambda_bounds,
        predictor_lambda,
        priors,
        fixed,
    )
    data, prior, fixed = adapter.data, adapter.priors, adapter.fixed
    lambda_, bounds = adapter.lambda_, adapter.bounds
    predictor_lambda = adapter.predictor_lambda
    sampler = sample_nuts(
        adapter.target,
        num_chains=num_chains,
        num_samples=num_samples,
        warmup_steps=warmup_steps,
        seed=seed,
        target_accept_prob=target_accept_prob,
        max_tree_depth=max_tree_depth,
        full_mass=full_mass,
        max_seconds=max_seconds,
    )
    shape = (num_chains, num_samples)
    sizes = dict(
        beta=(len(data.columns), len(data.responses)),
        predictor_mean=(len(data.predictors),),
        predictor_cov=(len(data.predictors),) * 2,
        residual_cov=(len(data.responses),) * 2,
        **{"lambda": ()},
    )
    draws = {key: np.full(shape + size, np.nan) for key, size in sizes.items()}
    draws["within_cov"] = (
        {
            assay: np.full(
                (*shape, len(data.tips), len(spec["traits"]), len(spec["traits"])),
                np.nan,
            )
            for assay, spec in data.assays.items()
        }
        if data.mode == "replicate"
        else {}
    )
    for c, d in np.ndindex(shape):
        z = {k: v[c, d] for k, v in sampler.draws.items()}
        if any(not np.isfinite(v).all() for v in z.values()):
            continue
        out = adapter.numpy_parameters(z)
        for key in sizes:
            draws[key][c, d] = out[key]
        for assay, values in out["within_cov"].items():
            draws["within_cov"][assay][c, d] = values
    p, f = len(data.predictors), data.design.shape[1]
    sz, sy = data.scale[:p], data.scale[p:]
    public = {k: v.copy() for k, v in draws.items() if k != "within_cov"}
    public["beta"] *= sy
    public["beta"][:, :, f:] /= sz[:, None]
    intercept = data.columns.index("Intercept")
    public["beta"][:, :, intercept] += data.center[p:] - np.einsum(
        "p,cdpq->cdq", data.center[:p], public["beta"][:, :, f:]
    )
    public["predictor_mean"] = public["predictor_mean"] * sz + data.center[:p]
    public["predictor_cov"] *= np.outer(sz, sz)
    public["residual_cov"] *= np.outer(sy, sy)
    public["within_cov"] = {
        a: v
        * np.outer(
            data.scale[data.assays[a]["indices"]], data.scale[data.assays[a]["indices"]]
        )
        for a, v in draws["within_cov"].items()
    }
    varied = {
        key: values
        for key, values in public.items()
        if key != "within_cov"
        and key not in fixed
        and not (key == "lambda" and lambda_ is not None)
    }
    for a, v in public["within_cov"].items():
        # Diagonal entries always vary; structural zeros should not get R-hat.
        varied["within_sd_" + a] = np.sqrt(np.diagonal(v, axis1=-2, axis2=-1))
        if data.assays[a]["covariance"] == "correlated" and v.shape[-1] > 1:
            ix = np.tril_indices(v.shape[-1], -1)
            sd = np.sqrt(np.diagonal(v, axis1=-2, axis2=-1))
            varied["within_correlation_" + a] = (
                v / (sd[..., :, None] * sd[..., None, :])
            )[..., ix[0], ix[1]]
    diagnostics = (
        summarize_coordinates(varied)
        if sampler.complete and varied
        else pd.DataFrame(columns=["rhat", "ess_bulk", "ess_tail"])
    )
    spec = dict(
        formula=formula,
        predictors=data.predictors,
        responses=data.responses,
        design_columns=data.columns,
        fixed_lambda=lambda_,
        lambda_bounds=bounds,
        predictor_lambda=predictor_lambda,
        fixed={k: v.tolist() for k, v in fixed.items()},
        standardization={
            t: (data.center[i], data.scale[i]) for i, t in enumerate(data.traits)
        },
        assay_spec={
            a: {k: v for k, v in s.items() if k != "indices"}
            for a, s in data.assays.items()
        },
        mode=data.mode,
        num_free_parameters=sum(int(np.prod(s)) for s in adapter.shapes.values()),
        latent_dimension=len(data.tips) * len(data.traits),
        compressed_observations=len(data.values),
        normalization_height=data.height,
        data_fingerprint=data.fingerprint,
    )
    spec["fingerprint"] = hashlib.sha256(
        json.dumps(dict(spec=spec, priors=prior), sort_keys=True).encode()
    ).hexdigest()
    return PCMPGLSHierarchicalResult(
        public, draws, sampler, diagnostics, prior, spec, data
    )
