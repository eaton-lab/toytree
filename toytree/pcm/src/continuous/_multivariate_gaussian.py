"""Multivariate Brownian geometry, matrix-normal inference and conditioning.

These private primitives use complete tip-major observations and a fixed root
value, either supplied or estimated as a plug-in mean. They allocate tip
covariance and individual node blocks, never an all-ancestral-pair covariance.
"""

from numbers import Integral

import numpy as np
from scipy.linalg import solve_triangular

from toytree.pcm.src._shared._inference_utils import cholesky, validate_tree
from toytree.pcm.src._shared.vcv import get_vcv_matrix_from_tree
from toytree.utils import ToytreeError


def _observations(y, kernel, root=None):
    """Validate complete numeric matrices and an optional fixed mean vector."""
    try:
        y, kernel = np.asarray(y, dtype=float), np.asarray(kernel, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("Multivariate observations must be numeric.") from exc
    if y.ndim != 2 or min(y.shape) == 0 or not np.isfinite(y).all():
        raise ToytreeError("Complete finite tip traits are required.")
    if kernel.shape != (len(y), len(y)):
        raise ToytreeError("The time kernel must match the number of tip rows.")
    if not np.allclose(kernel, kernel.T, rtol=1e-12, atol=0):
        raise ToytreeError("The time kernel must be symmetric.")
    if root is not None:
        try:
            root = np.asarray(root, dtype=float)
        except (TypeError, ValueError) as exc:
            raise ToytreeError("root must contain one finite value per trait.") from exc
        if root.shape != (y.shape[1],) or not np.isfinite(root).all():
            raise ToytreeError("root must contain one finite value per trait.")
    return y, kernel, root


def _diffusion(diffusion, ntraits=None):
    """Validate the SPD diffusion matrix used by the error-free BM primitives."""
    try:
        matrix = np.asarray(diffusion, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("diffusion must be a finite square matrix.") from exc
    if (
        matrix.ndim != 2
        or not matrix.shape[0]
        or matrix.shape[0] != matrix.shape[1]
        or (ntraits is not None and matrix.shape[0] != ntraits)
        or not np.isfinite(matrix).all()
    ):
        raise ToytreeError("diffusion must be a finite matrix matching the traits.")
    if not np.allclose(matrix, matrix.T, rtol=1e-12, atol=0):
        raise ToytreeError("diffusion must be symmetric.")
    matrix = matrix * 0.5 + matrix.T * 0.5
    return matrix, cholesky(matrix)


class GaussianTreeGeometry:
    """Retain shared tip times and derive one node-to-tip block when requested."""

    def __init__(self, tree):
        self.tree = validate_tree(tree)
        self.time = np.zeros(tree.nnodes)
        for node in tree.traverse("preorder"):
            if node.up is not None:
                self.time[node.idx] = float(self.time[node.up.idx]) + node.dist
        if not np.isfinite(self.time).all():
            raise ToytreeError("Root-to-node times overflow; rescale branch units.")
        self.kernel = get_vcv_matrix_from_tree(tree)
        self.descendants = [None] * tree.nnodes
        for node in tree.traverse("postorder"):
            self.descendants[node.idx] = (
                np.array([node.idx], dtype=int)
                if node.is_leaf()
                else np.concatenate([self.descendants[c.idx] for c in node.children])
            )

    def shared_time(self, index):
        """Return shared root-to-MRCA times between one node and every tip."""
        if (
            isinstance(index, (bool, np.bool_))
            or not isinstance(index, Integral)
            or not 0 <= index < self.tree.nnodes
        ):
            raise ToytreeError("index must identify one node in this tree.")
        descendants = self.descendants[index]
        # Any descendant tip has the same MRCA as this node with outside tips.
        # For inside tips, their common path ends exactly at the requested node.
        shared = self.kernel[descendants[0]].copy()
        shared[descendants] = self.time[index]
        return shared

    def brownian_tip_covariance(self, diffusion):
        """Return tip-major K kron R in original branch and trait units."""
        diffusion, _ = _diffusion(diffusion)
        with np.errstate(over="ignore", invalid="ignore"):
            result = np.kron(self.kernel, diffusion)
        if not np.isfinite(result).all():
            raise ToytreeError("Covariance overflows; rescale branch or trait units.")
        return result

    def brownian_node_blocks(self, diffusion, index):
        """Return a node's p-by-p variance and p-by-(n*p) tip cross covariance."""
        diffusion, _ = _diffusion(diffusion)
        shared = self.shared_time(index)
        with np.errstate(over="ignore", invalid="ignore"):
            variance = self.time[index] * diffusion
            cross = np.kron(shared[None, :], diffusion)
        if not np.isfinite(variance).all() or not np.isfinite(cross).all():
            raise ToytreeError("Covariance overflows; rescale branch or trait units.")
        return variance, cross


def profile_brownian(y, kernel, root=None):
    """Exactly profile the mean and SPD diffusion in an error-free BM model.

    An unknown root is a GLS mean vector. The ML diffusion is the whitened
    residual scatter divided by the number of tips, not a residual-df estimate.
    Column scaling is numerical only; the likelihood's Jacobian and returned
    parameters remain in original trait units. Singular scatter has no ordinary
    interior SPD ML solution and is rejected without regularization.
    """
    y, kernel, root = _observations(y, kernel, root)
    n, p = y.shape
    factor = cholesky(kernel)
    origin = y[0] if root is None else root
    with np.errstate(over="ignore", invalid="ignore"):
        centered = y - origin
    if not np.isfinite(centered).all():
        raise ToytreeError("Trait differences overflow; rescale trait units.")
    scales = np.max(np.abs(centered), axis=0)
    scales[scales == 0] = 1.0
    whitened = solve_triangular(factor, centered / scales, lower=True)
    coefficient = np.zeros(p)
    if root is None:
        design = solve_triangular(factor, np.ones(n), lower=True)
        coefficient = design @ whitened / (design @ design)
        whitened = whitened - design[:, None] * coefficient
    residual_scales = np.max(np.abs(whitened), axis=0)
    residual_scales[residual_scales == 0] = 1.0
    rank = int(np.linalg.matrix_rank(whitened / residual_scales))
    if rank < p:
        raise ToytreeError(
            "Trait residual scatter is rank deficient; reduce redundant traits, "
            "add informative observations, or supply a justified fixed root. "
            "No covariance regularization was added."
        )
    with np.errstate(over="ignore", invalid="ignore"):
        scatter = whitened.T @ whitened / n
        diffusion = scatter * scales[:, None] * scales[None, :]
        fitted_root = origin + coefficient * scales
    scatter_factor = cholesky(scatter)
    if (
        not np.isfinite(diffusion).all()
        or (np.diag(diffusion) <= 0).any()
        or not np.isfinite(fitted_root).all()
    ):
        raise ToytreeError("Fitted parameters exceed numeric range; rescale units.")
    logdet_time = 2 * np.log(np.diag(factor)).sum()
    logdet_diffusion = (
        2 * np.log(np.diag(scatter_factor)).sum() + 2 * np.log(scales).sum()
    )
    likelihood = -0.5 * (
        n * p * (1 + np.log(2 * np.pi)) + p * logdet_time + n * logdet_diffusion
    )
    if not np.isfinite(likelihood):
        raise ToytreeError("Nonfinite Gaussian likelihood; rescale units.")
    return dict(
        root=fitted_root,
        diffusion=diffusion,
        log_likelihood=float(likelihood),
        residual_rank=rank,
        mean_rank=p if root is None else 0,
    )


def brownian_log_likelihood(y, kernel, diffusion, root):
    """Evaluate the fixed-parameter matrix-normal density without a block inverse."""
    y, kernel, root = _observations(y, kernel, root)
    if root is None:
        raise ToytreeError("A fixed root vector is required for this evaluation.")
    diffusion, trait_factor = _diffusion(diffusion, y.shape[1])
    time_factor = cholesky(kernel)
    z = solve_triangular(time_factor, y - root, lower=True)
    z = solve_triangular(trait_factor, z.T, lower=True)
    n, p = y.shape
    likelihood = -0.5 * (
        n * p * np.log(2 * np.pi)
        + 2 * p * np.log(np.diag(time_factor)).sum()
        + 2 * n * np.log(np.diag(trait_factor)).sum()
        + np.sum(z**2)
    )
    if not np.isfinite(likelihood):
        raise ToytreeError("Nonfinite Gaussian likelihood; rescale units.")
    return float(likelihood)


def condition_brownian(y, geometry, diffusion, root):
    """Return conditional node means and p-by-p covariances at fixed parameters.

    With complete error-free observations, R cancels from the conditional mean.
    It still determines joint uncertainty. Root and noiseless tip covariances
    are exactly zero. Uncertainty in the estimated root or R is not integrated.
    """
    y, kernel, root = _observations(y, geometry.kernel, root)
    if root is None:
        raise ToytreeError("A fixed root vector is required for conditioning.")
    diffusion, _ = _diffusion(diffusion, y.shape[1])
    factor = cholesky(kernel)
    residual = solve_triangular(factor, y - root, lower=True)
    alpha = solve_triangular(factor.T, residual, lower=False)
    n, p = y.shape
    means = np.empty((geometry.tree.nnodes, p))
    covariances = np.zeros((geometry.tree.nnodes, p, p))
    means[:n], means[-1] = y, root
    for index in range(n, geometry.tree.nnodes - 1):
        shared = geometry.shared_time(index)
        whitened = solve_triangular(factor, shared, lower=True)
        explained = float(whitened @ whitened)
        variance = geometry.time[index] - explained
        tolerance = 1e-10 * max(geometry.time[index], explained, np.finfo(float).tiny)
        if variance < -tolerance:
            raise ToytreeError("Invalid negative conditional variance; check units.")
        means[index] = root + shared @ alpha
        # Remove subtraction roundoff only, never add process variance or jitter.
        covariances[index] = max(0.0, variance) * diffusion
    if not np.isfinite(means).all() or not np.isfinite(covariances).all():
        raise ToytreeError("Nonfinite conditional moments; rescale units.")
    return means, covariances


def positive_semidefinite(matrix, ntraits, name="covariance"):
    """Validate PSD in trait-standardized coordinates without adding variance.

    Zero-variance traits must have exactly zero cross covariance. Roundoff in
    eigenvalues is tolerated relative to the dimensionless correlation matrix;
    accepted entries are not clipped or replaced by a nearest-SPD approximation.
    """
    if np.iscomplexobj(matrix):
        raise ToytreeError(f"{name} must be real numeric values.")
    try:
        matrix = np.asarray(matrix, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            f"{name} must be a finite numeric covariance matrix."
        ) from exc
    if matrix.shape != (ntraits, ntraits) or not np.isfinite(matrix).all():
        raise ToytreeError(f"{name} must be a finite {ntraits}-by-{ntraits} matrix.")
    if not np.allclose(matrix, matrix.T, rtol=1e-12, atol=0):
        raise ToytreeError(f"{name} must be symmetric.")
    matrix = matrix * 0.5 + matrix.T * 0.5
    variance = np.diag(matrix)
    if (variance < 0).any():
        raise ToytreeError(f"{name} must be positive semidefinite.")
    zero = variance == 0
    if matrix[zero].any():
        raise ToytreeError(f"{name}: zero variance requires zero cross covariance.")
    if (~zero).any():
        scale = np.sqrt(variance[~zero])
        correlation = matrix[np.ix_(~zero, ~zero)] / scale[:, None] / scale[None, :]
        if (
            not np.isfinite(correlation).all()
            or np.linalg.eigvalsh(correlation)[0] < -64 * np.finfo(float).eps * ntraits
        ):
            raise ToytreeError(f"{name} must be positive semidefinite.")
    return matrix


def profile_block_mean(y, covariance, design, offset):
    """Profile active Gaussian mean columns against a fixed block covariance.

    Inputs are tip-major and numerically scaled by the caller. Exact zero
    columns are inactive, as required for a fixed-root OU optimum at alpha=0.
    Column normalization preserves identifiable near-BM drift. Returned
    uncertainty is conditional on covariance parameters, not parameter error.
    """
    factor = cholesky(covariance)
    with np.errstate(over="ignore", invalid="ignore"):
        centered = y - offset
    if not np.isfinite(centered).all():
        raise ToytreeError("Trait differences overflow; rescale trait units.")
    z = solve_triangular(factor, centered, lower=True)
    x = solve_triangular(factor, design, lower=True)
    coefficient = np.zeros(design.shape[1])
    scale = np.max(np.abs(x), axis=0) if x.shape[1] else np.empty(0)
    active = scale > 0
    if active.any():
        normalized = x[:, active] / scale[active]
        rank = int(np.linalg.matrix_rank(normalized))
        if rank != int(active.sum()):
            raise ToytreeError("Multivariate mean design is rank deficient.")
        coefficient[active] = (
            np.linalg.lstsq(normalized, z, rcond=None)[0] / scale[active]
        )
        residual = z - normalized @ (coefficient[active] * scale[active])
        condition = float(np.linalg.cond(x[:, active]))
    else:
        residual, rank, condition = z, 0, 1.0
    likelihood = -0.5 * (
        len(y) * np.log(2 * np.pi)
        + 2 * np.log(np.diag(factor)).sum()
        + residual @ residual
    )
    if not np.isfinite(likelihood) or not np.isfinite(coefficient).all():
        raise ToytreeError("Nonfinite Gaussian fit; check trait and branch units.")
    return dict(
        log_likelihood=float(likelihood),
        coefficient=coefficient,
        active=active,
        rank=rank,
        condition=condition,
        mean=offset + design @ coefficient,
        factor=factor,
    )


def conditional_block(variance, cross, factor, residual):
    """Condition one node block using the observation Cholesky and whitened data."""
    whitened = solve_triangular(factor, cross.T, lower=True)
    covariance = variance - whitened.T @ whitened
    covariance = covariance * 0.5 + covariance.T * 0.5
    # Only remove subtraction roundoff relative to the original node scale.
    # Scaling by prior marginal SDs avoids a trait's units hiding a bad block.
    scale = np.sqrt(np.maximum(np.diag(variance), np.finfo(float).tiny))
    standardized = covariance / scale[:, None] / scale[None, :]
    values, vectors = np.linalg.eigh(standardized)
    if values[0] < -1e-9:
        raise ToytreeError("Invalid negative conditional covariance; check units.")
    if values[0] < 0:
        standardized = (vectors * np.maximum(values, 0)) @ vectors.T
        covariance = standardized * scale[:, None] * scale[None, :]
    mean_shift = whitened.T @ residual
    if not np.isfinite(covariance).all() or not np.isfinite(mean_shift).all():
        raise ToytreeError("Nonfinite conditional moments; rescale units.")
    return mean_shift, covariance


def ou_covariance_blocks(shared, left_time, right_time, diffusion, alpha):
    """Return tip-major covariance for diagonal OU with a deterministic root.

    Every trait pair integrates the sum of its attraction rates up to the
    shared ancestor, then attenuates separately along each descendant path.
    Zero and small attraction use the exact BM limit and expm1 respectively.
    The caller supplies nonnegative elapsed times in one consistent unit.
    """
    shared = np.asarray(shared, dtype=float)
    alpha = np.asarray(alpha, dtype=float)
    rate = alpha[:, None] + alpha[None, :]
    duration = shared[:, None, :, None]
    summed = rate[None, :, None, :]
    integral = np.broadcast_to(
        duration, (len(left_time), len(alpha), len(right_time), len(alpha))
    ).copy()
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        np.divide(
            -np.expm1(-summed * duration), summed, out=integral, where=summed != 0
        )
        left = np.asarray(left_time)[:, None, None, None] - duration
        right = np.asarray(right_time)[None, None, :, None] - duration
        covariance = (
            integral
            * diffusion[None, :, None, :]
            * np.exp(-alpha[None, :, None, None] * left)
            * np.exp(-alpha[None, None, None, :] * right)
        )
    if not np.isfinite(covariance).all():
        raise ToytreeError("Nonfinite OU covariance; rescale branch or trait units.")
    return covariance.reshape(len(left_time) * len(alpha), len(right_time) * len(alpha))


def profile_separable(y, kernel, weights):
    """Exactly profile R and trait means with a common temporal design column.

    The caller centers/scales observations and supplies the same weights for
    each trait. A zero column fixes the centered mean to zero (the fixed-root
    BM boundary); a very small nonzero column still estimates an OU optimum.
    """
    y, kernel, _ = _observations(y, kernel)
    n, p = y.shape
    factor = cholesky(kernel)
    whitened = solve_triangular(factor, y, lower=True)
    design = solve_triangular(factor, weights, lower=True)
    scale = np.max(np.abs(design))
    active = bool(scale > 0)
    coefficient = np.zeros(p)
    if active:
        normalized = design / scale
        scaled_coefficient = normalized @ whitened / (normalized @ normalized)
        whitened = whitened - normalized[:, None] * scaled_coefficient
        coefficient = scaled_coefficient / scale
    residual_scales = np.max(np.abs(whitened), axis=0)
    residual_scales[residual_scales == 0] = 1.0
    rank = int(np.linalg.matrix_rank(whitened / residual_scales))
    if rank < p:
        raise ToytreeError(
            "Trait residual scatter is rank deficient; reduce redundant traits "
            "or add informative observations. No covariance regularization was added."
        )
    diffusion = whitened.T @ whitened / n
    trait_factor = cholesky(diffusion)
    likelihood = -0.5 * (
        n * p * (1 + np.log(2 * np.pi))
        + 2 * p * np.log(np.diag(factor)).sum()
        + 2 * n * np.log(np.diag(trait_factor)).sum()
    )
    if not np.isfinite(likelihood) or not np.isfinite(coefficient).all():
        raise ToytreeError(
            "Nonfinite matrix-normal fit; rescale trait or branch units."
        )
    return dict(
        log_likelihood=float(likelihood),
        diffusion=diffusion,
        coefficient=coefficient,
        active=np.full(p, active),
        rank=p if active else 0,
        condition=1.0,
        residual_rank=rank,
    )
