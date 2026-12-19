"""Categorical rate generation and its discrete-mixture interpretation."""
import numpy as np
import pytest
from scipy.special import gammaln
from scipy.stats import poisson
import toytree
from toytree.utils import ToytreeError


@pytest.mark.parametrize('stem', [0, 2])
def test_assignments_and_copy(stem):
    tree = toytree.tree('(a:0,b:2);')
    tree.treenode._dist = stem
    rng = np.random.default_rng(17)
    result = toytree.rtree.simulate_branch_rates(
        tree, 'discrete', category_rates=[2, 12], seed=rng)
    reference = np.random.default_rng(17)
    assignments = reference.choice(2, size=2 + bool(stem), p=[.5, .5])
    for node in result:
        if node.idx < len(assignments):
            assert node.rate_category == assignments[node.idx]
            assert node.rate == [2, 12][node.rate_category]
        else:
            assert node.rate_category is None
            assert node.rate == 7
        assert node.dist == node.expected_substitutions == node.time * node.rate
        assert not hasattr(tree[node.idx], 'rate_category')
    assert rng.random() == reference.random()
    assert tree[1].dist == 2
    assert tree.treenode.dist == stem


@pytest.mark.parametrize('kwargs', [
    {}, {'category_rates': []}, {'category_rates': [0]},
    {'category_rates': [np.inf]}, {'category_rates': [[1, 2]]},
    {'category_rates': [1, 2], 'category_weights': [.1, .1]},
    {'category_rates': [1, 2], 'category_weights': [-1, 2]},
    {'category_rates': [1, 2], 'category_weights': [np.nan, .5]},
    {'category_rates': [1, 2], 'category_weights': [1]},
    {'category_rates': [1], 'sigma': .1},
    {'category_rates': [1], 'mean_rate': 2},
])
def test_invalid_categories(kwargs):
    tree = toytree.tree('(a:1,b:1);')
    rng = np.random.default_rng(12)
    before = repr(rng.bit_generator.state)
    with pytest.raises(ToytreeError):
        toytree.rtree.simulate_branch_rates(tree, 'discrete', seed=rng, **kwargs)
    assert repr(rng.bit_generator.state) == before
    assert tree[0].dist == 1


def test_categories_other_models_and_degeneracies():
    tree = toytree.tree('(a:1,b:1);')
    with pytest.raises(ToytreeError):
        toytree.rtree.simulate_branch_rates(tree, 'strict', category_rates=[1])
    for rates, weights in [([2], [1]), ([2, 2], [.5, .5]), ([2, 9], [1, 0])]:
        result = toytree.rtree.simulate_branch_rates(
            tree, 'discrete', category_rates=rates, category_weights=weights, seed=1)
        assert all(n.rate == 2 for n in result)


def test_frequencies_and_mixture_likelihood():
    tree = toytree.rtree.unittree(2000, seed=3)
    rates, weights = np.array([2., 12.]), np.array([.3, .7])
    simulated = toytree.rtree.simulate_branch_rates(
        tree, 'discrete', category_rates=rates, category_weights=weights, seed=18)
    assert abs(np.mean([n.rate_category == 0 for n in simulated[:-1]]) - .3) < .03
    from toytree.mod._src.penalized_pseudolikelihood.discrete import _discrete_branch_pseudologlik
    edges = np.array([(n.idx, n.up.idx) for n in tree[:-1]])
    ages = np.array([n.height for n in tree])
    durations = np.array([n.dist for n in tree[:-1]])
    observed = np.random.default_rng(19).poisson([n.dist for n in simulated[:-1]])
    reference = np.log(sum(w * poisson.pmf(observed, durations * r)
                           for w, r in zip(weights, rates))).sum()
    actual = _discrete_branch_pseudologlik(rates, ages, edges,
        np.column_stack([observed, gammaln(observed + 1)]), weights, None)
    assert actual == pytest.approx(reference)


def test_discrete_fit_integration():
    tree = toytree.tree('(((a:1,b:1)AB:1,(c:1,d:1)CD:1)LEFT:2,((e:1,f:1)EF:2,(g:2,h:2)GH:1)RIGHT:1)ROOT;')
    observed = toytree.rtree.simulate_branch_rates(
        tree, 'discrete', category_rates=[2, 12], seed=17)
    fits = [observed.mod.edges_make_ultrametric_discrete(
        calibrations={'ROOT': 4}, ncategories=2, full=True,
        seed=seed, nstarts=starts) for seed, starts in [(12, 8), (39, 16)]]
    for fit in fits:
        assert fit['fit_usable']
        assert fit['effective_ncategories'] == 2
        assert not fit['boundary_reasons']
        assert fit['rates'][1] > 3 * fit['rates'][0]
        assert fit['tree'].treenode.height == pytest.approx(4)
    np.testing.assert_allclose(fits[0]['rates'], fits[1]['rates'], rtol=1e-4)
