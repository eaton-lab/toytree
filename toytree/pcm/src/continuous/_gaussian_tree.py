"""Scalar affine Gaussian tree moments and exact conditional calculations."""

import numpy as np
from scipy.linalg import solve_triangular

from toytree.pcm.src._shared._inference_utils import cholesky
from toytree.utils import ToytreeError


class ScalarGaussianTree:
    """Represent independent edge innovations without building all-node covariance."""

    def __init__(self, tree):
        self.tree = tree
        self.preorder = tuple(tree.traverse("preorder"))
        self.paths = []
        for node in tree:
            path = []
            while node.up is not None:
                path.append(node.idx)
                node = node.up
            self.paths.append(path)

    def covariance(self, attenuation, innovation, indices):
        """Return covariance only for the requested nodes, with a fixed root."""
        weights = np.zeros((len(indices), self.tree.nnodes - 1))
        for row, idx in enumerate(indices):
            multiplier = 1.0
            for edge in self.paths[idx]:
                weights[row, edge] = multiplier
                multiplier *= attenuation[edge]
        return (weights * innovation[:-1]) @ weights.T

    def mean_design(self, attenuation, edge_design, root_design, root_offset=0.0):
        """Propagate a linear mean design and a fixed-root offset along edges."""
        design = np.zeros_like(edge_design)
        offset = np.zeros(self.tree.nnodes)
        design[-1] = root_design
        offset[-1] = root_offset
        for node in self.preorder:
            if node.up is not None:
                design[node.idx] = (
                    attenuation[node.idx] * design[node.up.idx] + edge_design[node.idx]
                )
                offset[node.idx] = attenuation[node.idx] * offset[node.up.idx]
        return design, offset


def profile_gaussian_mean(y, covariance, design, offset):
    """Profile identifiable linear means against a stated Gaussian covariance.

    Exactly zero design columns are inactive at a boundary. Collinear active
    columns are rejected rather than assigning an arbitrary minimum-norm
    ancestral mean. Scaling columns before solving prevents loss of rank
    solely from small near-BM OU weights; raw conditioning is reported too.
    """
    factor = cholesky(covariance)
    z = solve_triangular(factor, y - offset, lower=True)
    x = solve_triangular(factor, design, lower=True)
    coefficient = np.zeros(design.shape[1])
    scale = np.max(np.abs(x), axis=0) if x.shape[1] else np.empty(0)
    active = scale > 0
    if active.any():
        normalized = x[:, active] / scale[active]
        rank = np.linalg.matrix_rank(normalized)
        if rank < int(active.sum()):
            raise ToytreeError(
                "Regime mean design is rank deficient; "
                "supply root_state or share optima."
            )
        if len(y) <= rank:
            raise ToytreeError(
                "There must be more tip observations than mean parameters."
            )
        coefficient[active] = (
            np.linalg.lstsq(normalized, z, rcond=None)[0] / scale[active]
        )
        residual = z - x @ coefficient
        condition = float(np.linalg.cond(x[:, active]))
    else:
        residual, rank, condition = z, 0, 1.0
    loglik = -0.5 * (
        len(y) * np.log(2 * np.pi)
        + 2 * np.log(np.diag(factor)).sum()
        + residual @ residual
    )
    if not np.isfinite(loglik) or not np.isfinite(coefficient).all():
        raise ToytreeError(
            "Nonfinite Gaussian fit; check units, covariance and bounds."
        )
    return dict(
        log_likelihood=float(loglik),
        coefficient=coefficient,
        active=active,
        rank=rank,
        condition=condition,
        mean=offset + design @ coefficient,
        factor=factor,
    )


def condition_gaussian(y, mean, covariance, stderr, ntips):
    """Condition latent node values on noisy tip measurements at fixed parameters."""
    observed = covariance[:ntips, :ntips].copy()
    observed.flat[:: ntips + 1] += stderr**2
    factor = cholesky(observed)
    cross = solve_triangular(factor, covariance[:ntips], lower=True)
    residual = solve_triangular(factor, y - mean[:ntips], lower=True)
    conditional_mean = mean + cross.T @ residual
    variance = np.diag(covariance) - np.sum(cross**2, axis=0)
    tolerance = 1e-10 * max(float(np.max(np.diag(covariance))), np.finfo(float).tiny)
    if np.any(variance < -tolerance):
        raise ToytreeError(
            "Invalid negative conditional variance; check covariance conditioning."
        )
    # Remove only subtraction roundoff, not physical negative process variance.
    variance = np.maximum(variance, 0)
    exact = np.flatnonzero(stderr == 0)
    conditional_mean[exact] = y[exact]
    variance[exact] = 0
    return conditional_mean, variance
