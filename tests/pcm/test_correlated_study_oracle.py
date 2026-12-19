"""Independent enumeration gates for the no-refit study oracle."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

import toytree
from validation.pcm_inference.analysis.oracle_correlated import fixed_q_messages


def test_oracle_matches_enumeration_with_partial_and_internal_evidence():
    """Enumerate all 256 assignments, including a zero edge and internal evidence."""
    tree = toytree.tree("(a:0,b:0.3,c:0.4);")
    q = np.array(
        [[0.0, 0.2, 0.4, 0], [0.3, 0, 0, 0.7], [0.8, 0, 0, 0.6], [0, 0.5, 0.1, 0]]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    prior = np.array([0.1, 0.2, 0.3, 0.4])
    evidence = np.array([[1.0, 1, 0, 0], [0, 1, 0, 1], [0, 0, 0, 1], [1, 1, 0, 0]])
    transitions = {n.idx: expm(q * n.dist) for n in tree[:-1]}
    total = 0.0
    marginals = np.zeros_like(evidence)
    for states in product(range(4), repeat=tree.nnodes):
        weight = prior[states[-1]]
        for node in tree:
            weight *= evidence[node.idx, states[node.idx]]
            if not node.is_root():
                weight *= transitions[node.idx][states[node.up.idx], states[node.idx]]
        total += weight
        for idx, state in enumerate(states):
            marginals[idx, state] += weight
    likelihood, posterior = fixed_q_messages(tree, q, prior, evidence)
    assert likelihood == pytest.approx(np.log(total), abs=1e-13, rel=0)
    np.testing.assert_allclose(posterior, marginals / total, atol=1e-13, rtol=0)


def test_oracle_preserves_impossible_zero_edge_observations():
    """Conflicting observations on identity transitions have zero likelihood."""
    tree = toytree.tree("(a:0,b:0);")
    likelihood, posterior = fixed_q_messages(
        tree,
        np.array([[-1.0, 1], [2.0, -2]]),
        np.array([0.5, 0.5]),
        np.array([[1.0, 0], [0, 1], [1, 1]]),
    )
    assert likelihood == -np.inf
    assert posterior is None


def test_unobserved_tree_marginals_equal_analytic_binary_endpoints():
    """Without evidence, marginal states follow the binary forward equations."""
    tree = toytree.tree("(a:0.2,b:3.0,c:100.0);")
    q = np.array([[-0.2, 0.2], [0.8, -0.8]])
    prior = np.array([0.7, 0.3])
    likelihood, posterior = fixed_q_messages(tree, q, prior, np.ones((4, 2)))
    assert likelihood == pytest.approx(0, abs=1e-13, rel=0)
    np.testing.assert_allclose(posterior[-1], prior, atol=1e-13, rtol=0)
    for node in tree[:-1]:
        p_one = 0.2 + (0.3 - 0.2) * np.exp(-node.dist)
        np.testing.assert_allclose(
            posterior[node.idx], [1 - p_one, p_one], atol=1e-13, rtol=0
        )
