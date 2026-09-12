"""Independent reference equations; do not import PCM fitting/simulation code."""

from itertools import product

import numpy as np
from scipy.linalg import expm


def path_covariance(tree, *, all_nodes=False):
    """Build BM covariance from an edge-incidence design, not MRCA routines."""
    nodes = list(tree) if all_nodes else list(tree[: tree.ntips])
    incidence = np.zeros((len(nodes), tree.nnodes - 1))
    for row, node in enumerate(nodes):
        while node.up is not None:
            incidence[row, node.idx] = 1
            node = node.up
    return (incidence * [node.dist for node in tree[:-1]]) @ incidence.T


def gaussian(y, covariance, design=None, *, profile_scale=True):
    """Evaluate dense Gaussian GLS equations with optional scale profiling."""
    y = np.asarray(y)
    X = np.ones((len(y), 1)) if design is None else np.asarray(design)
    precision = np.linalg.inv(covariance)
    information = X.T @ precision @ X
    beta = np.linalg.solve(information, X.T @ precision @ y)
    residual = y - X @ beta
    quad = residual @ precision @ residual
    scale = quad / len(y) if profile_scale else 1.0
    loglik = -0.5 * (
        len(y) * np.log(2 * np.pi * scale)
        + np.linalg.slogdet(covariance)[1]
        + quad / scale
    )
    return dict(
        beta=beta, sigma2=scale, loglik=loglik, information=information, quad=quad
    )


def enumerate_ctmc(tree, Q, prior, observations):
    """Sum every joint assignment, including missing tips and internal evidence."""
    k = len(prior)
    transitions = {node.idx: expm(Q * node.dist) for node in tree[:-1]}
    mass = 0.0
    posterior = np.zeros((tree.nnodes, k))
    for states in product(range(k), repeat=tree.nnodes):
        if any(states[idx] != value for idx, value in observations.items()):
            continue
        weight = prior[states[tree.treenode.idx]]
        for node in tree[:-1]:
            weight *= transitions[node.idx][states[node.up.idx], states[node.idx]]
        mass += weight
        posterior[np.arange(tree.nnodes), states] += weight
    return np.log(mass) if mass else -np.inf, posterior / mass if mass else posterior
