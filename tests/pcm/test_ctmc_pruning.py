"""Independent enumerated checks of the shared fixed-Q observation-mask engine."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

import toytree
from toytree.pcm.src.discrete._ctmc_pruning import CTMCPruning, transition_matrix
from toytree.utils import ToytreeError


def enumerate_states(tree, qmatrix, prior, allowed):
    """Sum complete assignments without pruning or a shared Q constructor."""
    transitions = {n.idx: expm(qmatrix * n.dist) for n in tree[:-1]}
    mass = np.zeros((tree.nnodes, len(prior)))
    total = 0.0
    for states in product(range(len(prior)), repeat=tree.nnodes):
        if not all(allowed[n.idx, states[n.idx]] for n in tree):
            continue
        weight = prior[states[tree.treenode.idx]]
        for node in tree[:-1]:
            weight *= transitions[node.idx][states[node.up.idx], states[node.idx]]
        total += weight
        for node in tree:
            mass[node.idx, states[node.idx]] += weight
    return np.log(total), mass / total


@pytest.mark.parametrize(
    "newick",
    [
        "((a:0.1,b:0.2):0.3,c:0.4);",
        "(a:0.1,b:0.2,c:0.4);",
        "((a:0,b:0.2):0,c:0.4);",
    ],
)
@pytest.mark.parametrize("internal_evidence", [False, True])
def test_compound_masks_match_enumeration(newick, internal_evidence):
    """Check marginalized hidden states on binary, star and zero-edge trees."""
    tree = toytree.tree(newick)
    # Observed-major (A, slow), (A, fast), (B, slow), (B, fast).
    q = np.array(
        [[0, 0.3, 0.2, 0], [0.1, 0, 0, 1.2], [0.4, 0, 0, 0.3], [0, 0.7, 0.1, 0]]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    allowed = np.ones((tree.nnodes, 4), dtype=bool)
    allowed[0] = [1, 1, 0, 0]
    allowed[1] = [0, 0, 1, 1]
    # Tip c is missing; optionally constrain the observed root character.
    if internal_evidence:
        allowed[-1] = [1, 1, 0, 0]
    prior = np.array([0.1, 0.2, 0.3, 0.4])
    with np.errstate(divide="ignore"):
        engine = CTMCPruning(tree, np.log(allowed.astype(float)))
    expected_ll, expected_p = enumerate_states(tree, q, prior, allowed)
    np.testing.assert_allclose(engine.log_likelihood(q, prior), expected_ll, atol=1e-12)
    np.testing.assert_allclose(engine.posteriors(q, prior), expected_p, atol=1e-12)


def test_tiny_transition_is_not_floored_or_removed():
    """Retain positive rare events and exact structurally impossible changes."""
    q = np.array([[-1e-25, 1e-25], [0.0, 0.0]])
    assert transition_matrix(q, 1)[0, 1] == pytest.approx(1e-25, rel=1e-12, abs=0)
    assert transition_matrix(q, 1)[1, 0] == 0
    np.testing.assert_array_equal(transition_matrix(q, 0), np.eye(2))


def test_impossible_constraints_remain_impossible():
    """Conflicting observations connected by zero paths have no posterior."""
    tree = toytree.tree("(a:0,b:0);")
    masks = np.array([[0, -np.inf], [-np.inf, 0], [0, 0]])
    engine = CTMCPruning(tree, masks)
    q = np.array([[-1.0, 1.0], [1.0, -1.0]])
    assert engine.log_likelihood(q, np.array([0.5, 0.5])) == -np.inf
    with pytest.raises(ToytreeError, match="posterior mass"):
        engine.posteriors(q, np.array([0.5, 0.5]))


@pytest.mark.parametrize("weight", [370.0, 400.0])
def test_scaled_likelihood_preserves_a_tiny_state_needed_by_later_evidence(weight):
    """Recompute in logs when a positive state vanishes before later conditioning."""
    tree = toytree.tree("(a:0,b:0,c:0);")
    evidence = np.array(
        [
            [-weight, -200.0, 0.0],
            [-weight, -600.0, 0.0],
            [0.0, -np.inf, -np.inf],
            [0.0, 0.0, 0.0],
        ]
    )
    engine = CTMCPruning(tree, evidence)
    q = np.zeros((3, 3))
    prior = np.full(3, 1 / 3)
    assert engine.log_likelihood(q, prior) == pytest.approx(
        -2 * weight - np.log(3), rel=0, abs=1e-12
    )
    posterior = engine.posteriors(q, prior)
    np.testing.assert_array_equal(posterior, [[1.0, 0.0, 0.0]] * tree.nnodes)


@pytest.mark.parametrize("weight", [740.0, 1000.0])
def test_scaled_likelihood_preserves_underflowing_soft_evidence(weight):
    """Finite log evidence remains informative even below exp's representable range."""
    tree = toytree.tree("(a:0,b:0);")
    evidence = np.array([[-weight, 0.0], [0.0, -np.inf], [0.0, 0.0]])
    engine = CTMCPruning(tree, evidence)
    assert engine.log_likelihood(
        np.zeros((2, 2)), np.array([0.5, 0.5])
    ) == pytest.approx(-weight - np.log(2), rel=0, abs=1e-12)


@pytest.mark.parametrize("weight", [270.0, 400.0])
def test_tiny_transition_to_weak_observation_retains_finite_likelihood(weight):
    """A supported transition times soft evidence may underflow ordinary arithmetic."""
    tree = toytree.tree("(a:1,b:0);")
    evidence = np.array(
        [[-weight, -np.inf, 0.0], [0.0, 0.0, 0.0], [-np.inf, 0.0, -np.inf]]
    )
    q = np.zeros((3, 3))
    q[1, 0], q[1, 1] = 1e-200, -1e-200
    ll = CTMCPruning(tree, evidence).log_likelihood(q, np.array([0.0, 1.0, 0.0]))
    assert ll == pytest.approx(-weight + np.log(1e-200), rel=0, abs=1e-12)


@pytest.mark.parametrize("weight", [160.0, 400.0])
def test_tiny_root_prior_times_weak_observation_retains_finite_likelihood(weight):
    """A rare root state can supply the only support compatible with evidence."""
    tree = toytree.tree("(a:1,b:0);")
    evidence = np.array([[-weight, 0.0, -np.inf], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    prior = np.array([1e-250, 0.0, 1.0])
    ll = CTMCPruning(tree, evidence).log_likelihood(np.zeros((3, 3)), prior)
    assert ll == pytest.approx(-weight + np.log(1e-250), rel=0, abs=1e-12)


def test_supported_subnormal_product_retains_log_likelihood_precision():
    """A nonzero subnormal product can already have substantial relative error."""
    tree = toytree.tree("(a:1,b:0);")
    evidence = np.array([[-np.inf, 0.0], [0.0, -np.inf], [-700.0, 0.0]])
    q = np.array([[-1e-15, 1e-15], [0.0, 0.0]])
    likelihood = CTMCPruning(tree, evidence).log_likelihood(q, [0.5, 0.5])
    expected = -700.0 + np.log(-np.expm1(-1e-15)) - np.log(2)
    assert likelihood == pytest.approx(expected, rel=0, abs=1e-12)
