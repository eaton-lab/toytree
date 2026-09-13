"""Fixed-Q likelihood and node conditioning for categorical observation masks.

This engine treats each row as log evidence over possible process states.
It knows nothing about how a Q matrix was parameterized or whether states
represent observed characters, hidden regimes, or character combinations.
"""

import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp

from toytree.utils import ToytreeError


def transition_matrix(qmatrix, length):
    """Compute exp(Q*t), retaining exact zero probabilities and tiny positives."""
    if length == 0:
        return np.eye(qmatrix.shape[0])
    prob = expm(qmatrix * length)
    if (
        not np.isfinite(prob).all()
        or np.min(prob) < -1e-12
        or not np.allclose(prob.sum(axis=1), 1.0, rtol=1e-7, atol=1e-10)
    ):
        raise ToytreeError(
            "Invalid CTMC transition probabilities; check rates and branch-time units."
        )
    # Only signed roundoff is removed. In particular, do not floor small
    # positive probabilities or make impossible transitions possible.
    return np.maximum(prob, 0.0)


class CTMCPruning:
    """Condition a finite-state tree process on explicit log observation masks."""

    def __init__(self, tree, log_evidence):
        self.tree = tree
        self.evidence = np.array(log_evidence, dtype=float, copy=True)
        if (
            self.evidence.ndim != 2
            or self.evidence.shape[0] != tree.nnodes
            or self.evidence.shape[1] < 1
            or np.isnan(self.evidence).any()
            or np.isposinf(self.evidence).any()
        ):
            raise ToytreeError("Invalid all-node log observation matrix.")
        self.nstates = self.evidence.shape[1]
        self.postorder = tuple(tree.traverse("postorder"))
        self.preorder = tuple(tree.traverse("preorder"))

    def messages(self, qmatrix):
        """Return subtree log likelihoods, child messages and log transitions."""
        likelihoods, messages, transitions = {}, {}, {}
        by_length = {}
        for node in self.postorder:
            loglik = self.evidence[node.idx].copy()
            for child in node.children:
                length = float(child.dist)
                if length not in by_length:
                    prob = transition_matrix(qmatrix, length)
                    with np.errstate(divide="ignore"):
                        by_length[length] = np.log(prob)
                transitions[child] = by_length[length]
                messages[child] = logsumexp(
                    transitions[child] + likelihoods[child][None, :], axis=1
                )
                loglik += messages[child]
            likelihoods[node] = loglik
        return likelihoods, messages, transitions

    def log_likelihood(self, qmatrix, root_prior):
        """Return the observed-data log likelihood, or -inf if impossible."""
        likelihoods, _, _ = self.messages(qmatrix)
        with np.errstate(divide="ignore"):
            return float(
                logsumexp(likelihoods[self.tree.treenode] + np.log(root_prior))
            )

    def posteriors(self, qmatrix, root_prior):
        """Return all-node marginal probabilities via inside/outside passes."""
        likelihoods, messages, transitions = self.messages(qmatrix)
        with np.errstate(divide="ignore"):
            up = {self.tree.treenode: np.log(root_prior)}
        posterior = np.zeros((self.tree.nnodes, self.nstates))
        for node in self.preorder:
            joint = up[node] + likelihoods[node]
            norm = logsumexp(joint)
            if not np.isfinite(norm):
                raise ToytreeError(
                    "Ancestral-state inference produced zero or invalid posterior mass "
                    f"at node {node.idx}. Check observations, fixed_rates "
                    "and root_prior."
                )
            posterior[node.idx] = np.exp(joint - norm)
            # Prefix/suffix sums preserve impossible states without -inf
            # subtraction and stay linear in the degree of a polytomy.
            children = node.children
            suffix = [np.zeros(self.nstates) for _ in range(len(children) + 1)]
            for i in range(len(children) - 1, -1, -1):
                suffix[i] = suffix[i + 1] + messages[children[i]]
            prefix = up[node] + self.evidence[node.idx]
            for i, child in enumerate(children):
                parent_weight = prefix + suffix[i + 1]
                up[child] = logsumexp(
                    parent_weight[:, None] + transitions[child], axis=0
                )
                prefix = prefix + messages[child]
        return posterior
