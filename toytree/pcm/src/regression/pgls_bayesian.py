"""Bayesian Gaussian PGLS with an optional CPU/float64 Pyro NUTS backend."""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.special import expit

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._bayesian_nuts import (
    NUTSTarget,
    optional_pyro,
    sample_nuts,
    summarize_coordinates,
)
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.pcm.src._shared.vcv import get_vcv_matrix_from_tree
from toytree.pcm.src.regression.pgls import _max_lambda, _prepare_pgls_inputs
from toytree.utils import ToytreeError

__all__ = ["pgls_bayesian", "PCMPGLSBayesianResult"]


@dataclass
class PCMPGLSBayesianResult:
    """Posterior draws retain (chain, draw, coefficient) dimensions.

    Summaries and prediction require complete chains. ``converged`` is a
    diagnostic gate, not a guarantee that the model is appropriate. Predictions
    replicate responses on the observed tips conditional on the supplied X/tree.
    """

    draws: dict = field(repr=False)
    design_columns: list
    retained_tips: tuple
    dropped_tips: tuple
    priors: dict
    normalization_height: float
    sampler: object = field(repr=False)
    diagnostics: pd.DataFrame = field(repr=False)
    _X: np.ndarray = field(repr=False)
    _V: np.ndarray = field(repr=False)
    _error: np.ndarray = field(repr=False)

    @property
    def complete(self):
        """Whether all requested chains finished."""
        return self.sampler.complete

    @property
    def converged(self):
        """Whether sampler and transformed-parameter diagnostic gates pass."""
        return self.sampler.converged and bool(
            (self.diagnostics.rhat <= 1.01).all()
            and (self.diagnostics.ess_bulk >= 400).all()
            and (self.diagnostics.ess_tail >= 400).all()
        )

    def summary(self, level=0.95):
        """Equal-tailed credible intervals with named coefficients."""
        if not self.complete:
            raise ToytreeError(
                "Incomplete chains: summaries are withheld; inspect sampler.chains."
            )
        if not np.isfinite(level) or not 0 < level < 1:
            raise ToytreeError("level must be between zero and one.")
        rows = []
        for name, values in self.draws.items():
            columns = self.design_columns if name == "beta" else [name]
            vals = values.reshape(-1, len(columns))
            for idx, column in enumerate(columns):
                x = vals[:, idx]
                rows.append(
                    dict(
                        parameter=column if name == "beta" else name,
                        mean=x.mean(),
                        sd=x.std(ddof=1),
                        median=np.median(x),
                        lower=np.quantile(x, (1 - level) / 2),
                        upper=np.quantile(x, (1 + level) / 2),
                    )
                )
        return pd.DataFrame(rows).set_index("parameter")

    def posterior_predictive(self, n=100, seed=None):
        """Replicated observed-tip responses, including known response errors.

        This is not leave-one-out prediction or prediction for new species.
        Each row is a jointly correlated replicate in retained-tip order.
        """
        n = validate_positive_int(n, "n")
        if not self.complete:
            raise ToytreeError("Posterior prediction requires complete chains.")
        rng = get_rng(seed)
        beta = self.draws["beta"].reshape(-1, len(self.design_columns))
        sigma = self.draws["sigma"].reshape(-1)
        lam = self.draws["lambda"].reshape(-1)
        values = []
        for idx in rng.integers(len(beta), size=n):
            C = lam[idx] * self._V
            np.fill_diagonal(C, np.diag(self._V))
            C = sigma[idx] ** 2 * C + np.diag(self._error)
            values.append(
                self._X @ beta[idx] + np.linalg.cholesky(C) @ rng.normal(size=len(C))
            )
        return pd.DataFrame(values, columns=self.retained_tips)

    def __repr__(self):
        """Return execution and convergence status without pooling draws."""
        return (
            f"PCMPGLSBayesianResult(nobs={len(self.retained_tips)}, "
            f"complete={self.complete}, converged={self.converged})"
        )


def _vector(value, size, name, positive=False):
    try:
        array = np.broadcast_to(np.asarray(value, dtype=float), (size,)).copy()
    except (ValueError, TypeError) as exc:
        raise ToytreeError(
            f"{name} must be a scalar or one value per coefficient."
        ) from exc
    if not np.isfinite(array).all() or (positive and np.any(array <= 0)):
        raise ToytreeError(
            f"{name} must be finite" + (" and positive." if positive else ".")
        )
    return array


def _make_target(
    X,
    y,
    V,
    error,
    beta_loc,
    beta_scale,
    sigma_scale,
    lambda_bounds,
    lambda_prior,
    lambda_,
    sigma,
):
    """Build a differentiable marginalized likelihood and transformed priors."""
    _, torch = optional_pyro()

    def tensor(x):
        return torch.tensor(x, dtype=torch.float64)

    X, y, V, error = map(tensor, (X, y, V, error))
    loc, scale = map(tensor, (beta_loc, beta_scale))
    lo, hi = lambda_bounds
    a, b = lambda_prior
    shapes = {"beta": (X.shape[1],)}
    if sigma is None:
        shapes["log_sigma"] = ()
    if lambda_ is None:
        shapes["lambda_logit"] = ()

    def potential(z):
        beta = z["beta"]
        sd = z["log_sigma"].exp() if sigma is None else tensor(sigma)
        u = z["lambda_logit"].sigmoid() if lambda_ is None else None
        lam = lo + (hi - lo) * u if lambda_ is None else tensor(lambda_)
        covariance = sd.square() * (
            lam * V + (1 - lam) * torch.diag(V.diag())
        ) + torch.diag(error)
        factor = torch.linalg.cholesky(covariance)
        logp = torch.distributions.MultivariateNormal(
            X @ beta, scale_tril=factor
        ).log_prob(y)
        logp = logp + torch.distributions.Normal(loc, scale).log_prob(beta).sum()
        if sigma is None:
            logp = (
                logp
                + torch.distributions.HalfNormal(tensor(sigma_scale)).log_prob(sd)
                + z["log_sigma"]
            )
        if lambda_ is None:
            # Beta prior on the unit interval, transformed to explicit bounds.
            # Stable log-sigmoid terms include the logit Jacobian exactly once.
            q = z["lambda_logit"]
            logp = (
                logp
                + a * torch.nn.functional.logsigmoid(q)
                + b * torch.nn.functional.logsigmoid(-q)
            )
            logp = (
                logp
                + torch.lgamma(tensor(a + b))
                - torch.lgamma(tensor(a))
                - torch.lgamma(tensor(b))
            )
        return -logp

    def initialize(rng):
        result = {
            "beta": np.linalg.lstsq(X.numpy(), y.numpy(), rcond=None)[0]
            + rng.normal(0, 0.05, X.shape[1])
        }
        if sigma is None:
            result["log_sigma"] = np.array(np.log(sigma_scale) + rng.normal(0, 0.1))
        if lambda_ is None:
            result["lambda_logit"] = np.array(rng.normal(0, 0.2))
        return result

    return NUTSTarget(
        potential,
        initialize,
        shapes,
        metadata={"model": "PGLS", "likelihood": "dense Gaussian"},
    )


@add_subpackage_method(PhyloCompAPI)
def pgls_bayesian(
    tree,
    formula,
    data=None,
    *,
    y_stderr=None,
    lambda_=None,
    lambda_bounds=(0.0, 1.0),
    beta_loc=0.0,
    beta_scale=5.0,
    sigma_scale=1.0,
    lambda_prior=(1.0, 1.0),
    sigma=None,
    backend="pyro",
    epsilon=1e-12,
    num_chains=4,
    num_samples=1000,
    warmup_steps=500,
    seed=None,
    target_accept_prob=0.9,
    max_tree_depth=8,
    max_seconds=None,
):
    """Sample Bayesian PGLS coefficients and covariance parameters using NUTS.

    Uses y ~ Normal(X beta, sigma**2 V_lambda + diag(y_stderr**2)). The
    working tree is normalized to root height one, exactly as in ``pgls``.
    Predictors and tree are fixed. Missing formula rows are excluded using the
    same preparation as frequentist PGLS. Missing SE values follow ``pgls``
    (zero error). No predictor measurement-error model is implied.

    Parameters
    ----------
    tree, formula, data, y_stderr, epsilon
        Same alignment, formula and branch-floor conventions as ``pgls``.
    lambda_ : float or None
        Fixed residual lambda, or None to sample it.
    lambda_bounds : pair, default=(0, 1)
        Explicit prior support, within the fitted tree's admissible bounds.
        Unlike frequentist pgls, the default prior excludes lambda > 1.
    beta_loc, beta_scale : scalar or sequence
        Independent Normal coefficient priors in Patsy design-column order.
        Scales must be positive. Priors are in input-data units; no automatic
        centering, standardization or empirical prior fitting is performed.
    sigma_scale : positive float
        HalfNormal prior scale for residual SD on the normalized tree.
    lambda_prior : pair of positive floats
        Beta shape parameters on (lambda-lo)/(hi-lo). Default is uniform.
    sigma : positive float or None
        Fix residual SD (useful for reference checks), or sample it.
    backend : str
        Currently only 'pyro'. Optional pyro-ppl and torch are imported on use.
    num_chains, num_samples, warmup_steps, seed, target_accept_prob,
    max_tree_depth, max_seconds
        Optional NUTS runner settings. Draw count excludes warmup. At least
        two chains are required. Failed chains retain their prefixes and
        withhold summaries; convergence requires R-hat <= 1.01, bulk/tail
        ESS >= 400, and no divergences. CPU float64 dense factorization costs
        O(n**3) per potential evaluation; this is not the pruning backend.

    Returns
    -------
    PCMPGLSBayesianResult
        Draws, priors, analysis sample, chain diagnostics and replicated-tip
        posterior prediction. Inspect complete and converged before inference.
    """
    if backend != "pyro":
        raise ToytreeError("backend must be 'pyro'.")
    fit_tree, ymat, xmat, error = _prepare_pgls_inputs(
        tree, formula, data, y_stderr, epsilon
    )
    X, y = xmat.to_numpy(float), ymat.iloc[:, 0].to_numpy(float)
    from toytree.pcm.src._shared._inference_utils import validate_design

    validate_design(X, y)
    loc = _vector(beta_loc, X.shape[1], "beta_loc")
    scale = _vector(beta_scale, X.shape[1], "beta_scale", True)
    sigma_scale = float(_vector(sigma_scale, 1, "sigma_scale", True)[0])
    bounds = _vector(lambda_bounds, 2, "lambda_bounds")
    prior = _vector(lambda_prior, 2, "lambda_prior", True)
    if not 0 <= bounds[0] < bounds[1] <= _max_lambda(fit_tree):
        raise ToytreeError(
            "lambda_bounds must increase within the tree's admissible interval."
        )
    if lambda_ is not None:
        lambda_ = float(_vector(lambda_, 1, "lambda_")[0])
        if not bounds[0] <= lambda_ <= bounds[1]:
            raise ToytreeError("Fixed lambda must lie within lambda_bounds.")
    if sigma is not None:
        sigma = float(_vector(sigma, 1, "sigma", True)[0])
    V = get_vcv_matrix_from_tree(fit_tree)
    target = _make_target(
        X, y, V, error, loc, scale, sigma_scale, bounds, prior, lambda_, sigma
    )
    sampled = sample_nuts(
        target,
        num_chains=num_chains,
        num_samples=num_samples,
        warmup_steps=warmup_steps,
        seed=seed,
        target_accept_prob=target_accept_prob,
        max_tree_depth=max_tree_depth,
        max_seconds=max_seconds,
    )
    shape = (num_chains, num_samples)
    draws = dict(
        beta=sampled.draws["beta"],
        sigma=np.exp(sampled.draws["log_sigma"])
        if sigma is None
        else np.full(shape, sigma),
        **{
            "lambda": bounds[0]
            + (bounds[1] - bounds[0]) * expit(sampled.draws["lambda_logit"])
            if lambda_ is None
            else np.full(shape, lambda_)
        },
    )
    varied = {"beta": draws["beta"]}
    if sigma is None:
        varied["sigma"] = draws["sigma"]
    if lambda_ is None:
        varied["lambda"] = draws["lambda"]
    diagnostics = summarize_coordinates(varied) if sampled.complete else pd.DataFrame()
    return PCMPGLSBayesianResult(
        draws,
        list(xmat.columns),
        tuple(ymat.index),
        tuple(i for i in tree.get_tip_labels() if i not in ymat.index),
        dict(
            beta_loc=loc.tolist(),
            beta_scale=scale.tolist(),
            sigma_scale=sigma_scale,
            lambda_bounds=bounds.tolist(),
            lambda_prior=prior.tolist(),
            fixed_lambda=lambda_,
            fixed_sigma=sigma,
        ),
        float(tree.treenode.height),
        sampled,
        diagnostics,
        X,
        V,
        error,
    )
