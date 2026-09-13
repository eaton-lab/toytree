"""Fixed-Q likelihood and node conditioning for categorical observation masks.

This engine treats each row as log evidence over possible process states.
It knows nothing about how a Q matrix was parameterized or whether states
represent observed characters, hidden regimes, or character combinations.
"""

import math

import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp

from toytree.utils import ToytreeError

_TINY = np.finfo(float).tiny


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
            "Invalid CTMC transition probabilities; "
            "check rates and branch-time units."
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
        """Scale partial likelihoods, using logs before relative precision is lost.

        Every child product is rescaled before another is applied, including
        polytomies. Structural zeros stay zero. If a mathematically positive
        state entry enters the subnormal range or underflows, recompute in logs:
        that state might be the only one permitted by evidence farther up.
        """
        root_prior = np.asarray(root_prior, dtype=float)
        shifts = np.max(self.evidence, axis=1)
        if np.isneginf(shifts).any():
            return -np.inf
        weights = np.exp(self.evidence - shifts[:, None])
        if np.any((weights < _TINY) & np.isfinite(self.evidence)):
            return self._log_likelihood_log(qmatrix, root_prior)
        partials = np.empty_like(weights)
        # Batch matrix exponentials and validate the entire block once. This
        # avoids repeating small-array validation overhead for every duration.
        lengths = np.unique([float(n.dist) for n in self.tree[:-1]])
        positive_lengths = lengths[lengths > 0]
        block = expm(positive_lengths[:, None, None] * qmatrix)
        if block.size and (
            not np.isfinite(block).all()
            or block.min() < -1e-12
            or np.max(np.abs(block.sum(axis=-1) - 1.0)) > 1.001e-7
        ):
            raise ToytreeError(
                "Invalid CTMC transition probabilities; "
                "check rates and branch-time units."
            )
        by_length = dict(zip(positive_lengths, np.maximum(block, 0.0)))
        by_length[0.0] = np.eye(self.nstates)
        scale = float(shifts.sum())
        for node in self.postorder:
            value = weights[node.idx].copy()
            for child in node.children:
                length = float(child.dist)
                transition = by_length[length]
                descendant = partials[child.idx]
                message = transition @ descendant
                if np.any(message < _TINY):
                    support = (transition > 0) @ (descendant > 0)
                    if np.any((message < _TINY) & support):
                        return self._log_likelihood_log(qmatrix, root_prior)
                positive = (value > 0) & (message > 0)
                value *= message
                if np.any((value < _TINY) & positive):
                    return self._log_likelihood_log(qmatrix, root_prior)
                normalizer = float(value.max())
                if normalizer == 0:
                    return -np.inf
                value /= normalizer
                scale += math.log(normalizer)
            partials[node.idx] = value
        weighted = root_prior * partials[self.tree.treenode.idx]
        if np.any(
            (weighted < _TINY)
            & (root_prior > 0)
            & (partials[self.tree.treenode.idx] > 0)
        ):
            return self._log_likelihood_log(qmatrix, root_prior)
        total = float(weighted.sum())
        return scale + math.log(total) if total > 0 else -np.inf

    def _log_likelihood_log(self, qmatrix, root_prior):
        """Retain every finite state log weight when scaled arithmetic underflows."""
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
