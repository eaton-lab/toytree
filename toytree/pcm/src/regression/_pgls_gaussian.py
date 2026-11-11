"""Dense Gaussian regression primitives, with explicit tip-major ordering.

These routines do not import optional Bayesian dependencies. Tree kernels are
normalized before fitting; observation covariances remain in absolute units.
"""

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import pandas as pd
from patsy import PatsyError, dmatrix
from scipy.linalg import block_diag, cho_solve, solve_triangular

from toytree.pcm.src._shared._inference_utils import (
    node_indices,
    tip_dataframe,
    validate_design,
    validate_tree,
)
from toytree.pcm.src._shared.validation import validate_finite_float
from toytree.pcm.src._shared.vcv import get_vcv_matrix_from_tree
from toytree.utils import ToytreeError


@dataclass
class GaussianRegressionData:
    """Snapshot of aligned, complete observations and a normalized kernel."""

    y: np.ndarray
    x: np.ndarray
    kernel: np.ndarray
    error: np.ndarray
    tips: tuple
    responses: tuple
    columns: tuple
    height: float
    formula: str


def lambda_settings(value, bounds):
    """Validate explicit lambda support without accepting Boolean controls."""
    try:
        lo, hi = bounds
    except (TypeError, ValueError) as exc:
        raise ToytreeError("lambda_bounds must contain two ordered values.") from exc
    lo = validate_finite_float(lo, "lambda_bounds lower")
    hi = validate_finite_float(hi, "lambda_bounds upper")
    if not 0 <= lo < hi <= 1:
        raise ToytreeError("lambda_bounds must satisfy 0 <= lower < upper <= 1.")
    if value is not None:
        value = validate_finite_float(value, "lambda_")
        if not lo <= value <= hi:
            raise ToytreeError("lambda_ must lie within lambda_bounds.")
    return value, (lo, hi)


def covariance_kernel(kernel, lambda_):
    """Scale shared covariance while preserving each tip's diagonal."""
    result = lambda_ * kernel
    np.fill_diagonal(result, np.diag(kernel))
    return result


def error_blocks(tree, source, responses):
    """Align all labeled tip error blocks and require finite symmetric PSD."""
    n, q = tree.ntips, len(responses)
    blocks = np.zeros((n, q, q))
    if source is None:
        return blocks
    if not isinstance(source, Mapping):
        raise ToytreeError("error_cov must map every tip to a covariance matrix.")
    indices = node_indices(tree, pd.Index(list(source)))
    if set(indices) != set(range(n)):
        raise ToytreeError("error_cov must contain exactly one block per tip.")
    for idx, matrix in zip(indices, source.values()):
        if isinstance(matrix, pd.DataFrame):
            if (
                not matrix.index.is_unique
                or not matrix.columns.is_unique
                or set(matrix.index) != set(responses)
                or set(matrix.columns) != set(responses)
            ):
                raise ToytreeError("error_cov axes must match response labels.")
            matrix = matrix.loc[list(responses), list(responses)]
        if np.iscomplexobj(matrix):
            raise ToytreeError("error_cov must be real.")
        try:
            matrix = np.asarray(matrix, dtype=float)
        except (TypeError, ValueError) as exc:
            raise ToytreeError("error_cov must contain numeric matrices.") from exc
        if matrix.shape != (q, q) or not np.isfinite(matrix).all():
            raise ToytreeError("error_cov blocks must be finite q by q matrices.")
        if not np.allclose(matrix, matrix.T, atol=0, rtol=1e-10):
            raise ToytreeError("error_cov blocks must be symmetric.")
        matrix = (matrix + matrix.T) / 2
        # No eigenvalue clipping: altering supplied uncertainty alters the model.
        if np.linalg.eigvalsh(matrix).min() < 0:
            raise ToytreeError("error_cov blocks must be positive semidefinite.")
        blocks[idx] = matrix
    return blocks


def prepare_regression(tree, responses, formula, data, error_cov=None):
    """Require complete labeled Gaussian responses and a RHS-only design."""
    validate_tree(tree)
    if isinstance(responses, str):
        responses = [responses]
    try:
        responses = tuple(responses)
    except TypeError as exc:
        raise ToytreeError("responses must be a sequence of column names.") from exc
    if (
        not responses
        or any(not isinstance(i, str) or not i.strip() for i in responses)
        or len(set(responses)) != len(responses)
    ):
        raise ToytreeError("responses must contain unique nonempty column names.")
    if not isinstance(formula, str) or not formula.strip().startswith("~"):
        raise ToytreeError("formula must be RHS-only, for example '~ tf + stage'.")
    frame = tip_dataframe(tree, data)
    if not set(responses).issubset(frame.columns):
        raise ToytreeError("All response columns must occur in data.")
    for name in responses:
        series = frame[name]
        if (
            not pd.api.types.is_numeric_dtype(series)
            or pd.api.types.is_bool_dtype(series)
            or np.iscomplexobj(series)
        ):
            raise ToytreeError("Responses must be real continuous numeric data.")
    y = frame.loc[:, list(responses)].to_numpy(dtype=float)
    try:
        design = dmatrix(formula, frame, return_type="dataframe", NA_action="raise")
    except (PatsyError, ValueError, TypeError) as exc:
        raise ToytreeError(f"Invalid or incomplete regression design: {exc}") from exc
    x = design.to_numpy(dtype=float)
    validate_design(x, y)
    # Distances are summed explicitly, including non-ultrametric trees.
    times = np.zeros(tree.nnodes)
    for node in tree.traverse("preorder"):
        if node.up is not None:
            times[node.idx] = times[node.up.idx] + node.dist
    height = float(times[: tree.ntips].max())
    if not np.isfinite(height) or height <= 0:
        raise ToytreeError("Regression requires a positive finite tree height.")
    kernel = get_vcv_matrix_from_tree(tree) / height
    return GaussianRegressionData(
        y,
        x,
        kernel,
        error_blocks(tree, error_cov, responses),
        tuple(tree.get_tip_labels()),
        responses,
        tuple(design.columns),
        height,
        formula,
    )


def whitened_regression(y, x, covariance):
    """Solve GLS by whitened QR and return ML likelihood ingredients."""
    factor = np.linalg.cholesky(covariance)
    wx = solve_triangular(factor, x, lower=True, check_finite=False)
    wy = solve_triangular(factor, y, lower=True, check_finite=False)
    orthogonal, triangular = np.linalg.qr(wx, mode="reduced")
    coefficients = solve_triangular(
        triangular,
        orthogonal.T @ wy,
        check_finite=False,
    )
    residual = wy - wx @ coefficients
    inverse_r = solve_triangular(
        triangular,
        np.eye(triangular.shape[0]),
        check_finite=False,
    )
    information_inverse = inverse_r @ inverse_r.T
    logdet = 2 * np.log(np.diag(factor)).sum()
    return coefficients, residual, information_inverse, logdet, factor


def separable_profile(y, x, kernel, lambda_):
    """Profile B and Sigma analytically under a matrix-normal likelihood."""
    n, q = y.shape
    if n - x.shape[1] < q:
        raise ToytreeError("Residual degrees of freedom must be at least q.")
    covariance = covariance_kernel(kernel, lambda_)
    beta, resid, inverse, logdet, _ = whitened_regression(y, x, covariance)
    factor_c = np.linalg.cholesky(covariance)
    wy = solve_triangular(factor_c, y, lower=True, check_finite=False)
    column_scale = np.linalg.norm(wy, axis=0)
    column_scale[column_scale == 0] = 1
    singular_values = np.linalg.svd(resid / column_scale, compute_uv=False)
    if singular_values[-1] <= np.finfo(float).eps * max(n, q) * max(
        1, singular_values[0]
    ):
        raise np.linalg.LinAlgError("Singular residual covariance; ML is unbounded.")
    sigma = resid.T @ resid / n
    factor = np.linalg.cholesky(sigma)
    logdet_sigma = 2 * np.log(np.diag(factor)).sum()
    ll = -0.5 * (n * q * (np.log(2 * np.pi) + 1) + q * logdet + n * logdet_sigma)
    return dict(
        beta=beta,
        sigma=sigma,
        vcov=np.kron(inverse, sigma),
        log_likelihood=float(ll),
        lambda_=float(lambda_),
    )


def dense_profile(y, x, kernel, error, sigma, lambda_, gradient=False):
    """Profile coefficients under absolute within-tip observation errors.

    The optional derivative is with respect to symmetric Sigma and lambda.
    It is the ML envelope derivative, without a REML information determinant.
    """
    n, q = y.shape
    c = covariance_kernel(kernel, lambda_)
    covariance = np.kron(c, sigma) + block_diag(*error)
    design = np.kron(x, np.eye(q))
    beta, residual, vcov, logdet, factor = whitened_regression(
        y.ravel(),
        design,
        covariance,
    )
    ll = -0.5 * (n * q * np.log(2 * np.pi) + logdet + residual @ residual)
    result = dict(
        beta=beta.reshape(x.shape[1], q),
        sigma=sigma,
        vcov=vcov,
        log_likelihood=float(ll),
        lambda_=float(lambda_),
    )
    if gradient:
        alpha = solve_triangular(factor.T, residual, check_finite=False)
        precision = cho_solve((factor, True), np.eye(n * q), check_finite=False)
        sensitivity = 0.5 * (precision - np.outer(alpha, alpha))
        blocks = sensitivity.reshape(n, q, n, q)
        sigma_gradient = np.einsum("ij,iajb->ab", c, blocks)
        offdiagonal = kernel.copy()
        np.fill_diagonal(offdiagonal, 0)
        lambda_gradient = np.sum(sensitivity * np.kron(offdiagonal, sigma))
        return result, sigma_gradient, float(lambda_gradient)
    return result
