"""Labeled multivariate Gaussian phylogenetic regression simulation."""

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import tip_dataframe
from toytree.pcm.src._shared.validation import get_rng
from toytree.pcm.src.regression._pgls_gaussian import (
    covariance_kernel,
    error_blocks,
    lambda_settings,
    prepare_regression,
)
from toytree.utils import ToytreeError

__all__ = ["simulate_pgls_multivariate"]


@add_subpackage_method(PhyloCompAPI)
def simulate_pgls_multivariate(
    tree,
    formula,
    coefficients,
    sigma,
    data=None,
    *,
    lambda_=1.0,
    error_cov=None,
    seed=None,
):
    """Simulate correlated continuous responses conditional on fixed predictors.

    Parameters
    ----------
    tree : ToyTree
        Rooted tree with nonnegative edges and a positive maximum tip depth.
        Covariance is normalized to root height one, as in pgls_multivariate.
    formula : str
        RHS-only formula, for example ``"~ tf"``.
    coefficients : pandas.DataFrame
        Rows name every Patsy design column; columns name unique responses.
        Axes are aligned explicitly. Responses must not occur in predictor data.
    sigma : array or pandas.DataFrame
        Positive-semidefinite process covariance, in response units. A labeled
        matrix aligns both axes; an array follows coefficient response order.
    data : pandas.DataFrame or None
        Complete labeled predictor observations, or tree-attached features.
    lambda_ : float
        Pagel lambda in [0, 1], fixed for this simulation.
    error_cov : mapping or None
        Known observation-error blocks as accepted by pgls_multivariate.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence or None
        Random stream following the standard simulation contract.

    Returns
    -------
    pandas.DataFrame
        One joint response realization, indexed by tree tip names. Gaussian
        residuals have covariance C_lambda kron Sigma plus supplied errors.
        Predictor measurement error and biological replicates are not generated.
    """
    if not isinstance(coefficients, pd.DataFrame) or not coefficients.index.is_unique:
        raise ToytreeError("coefficients must be a DataFrame with unique design rows.")
    lam, _ = lambda_settings(lambda_, (0.0, 1.0))
    if lam is None:
        raise ToytreeError("Simulation requires a fixed lambda_.")
    responses = tuple(coefficients.columns)
    frame = tip_dataframe(tree, data)
    if set(responses).intersection(frame.columns):
        raise ToytreeError("Response names must not occur in predictor data.")
    for name in responses:
        frame[name] = 0.0
    prepared = prepare_regression(tree, responses, formula, frame, error_cov)
    if set(coefficients.index) != set(prepared.columns):
        raise ToytreeError("Coefficient rows must match all design columns exactly.")
    if np.iscomplexobj(coefficients):
        raise ToytreeError("Coefficients must be real and finite.")
    try:
        beta = coefficients.loc[list(prepared.columns)].to_numpy(dtype=float)
    except (ValueError, TypeError) as exc:
        raise ToytreeError("Coefficients must be real and finite.") from exc
    if not np.isfinite(beta).all():
        raise ToytreeError("Coefficients must be real and finite.")
    process = error_blocks(tree, {tip: sigma for tip in prepared.tips}, responses)[0]
    c = covariance_kernel(prepared.kernel, lam)
    eig_c, vectors_c = np.linalg.eigh(c)
    eig_s, vectors_s = np.linalg.eigh(process)
    if eig_c.min() < -1e-12 * max(1, eig_c.max()):
        raise ToytreeError("Tree covariance is not positive semidefinite.")
    # Only roundoff-level negative eigenvalues are truncated in a PSD square
    # root. No positive variance floor is introduced for exact zero directions.
    factor_c = vectors_c * np.sqrt(np.maximum(eig_c, 0))
    factor_s = vectors_s * np.sqrt(np.maximum(eig_s, 0))
    rng = get_rng(seed)
    observed = prepared.x @ beta
    observed += factor_c @ rng.normal(size=prepared.y.shape) @ factor_s.T
    for idx, block in enumerate(prepared.error):
        eig, vectors = np.linalg.eigh(block)
        observed[idx] += (vectors * np.sqrt(np.maximum(eig, 0))) @ rng.normal(
            size=len(responses)
        )
    return pd.DataFrame(observed, index=prepared.tips, columns=responses)
