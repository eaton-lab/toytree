"""Independent topology and mutation checks for the six public move methods."""

from itertools import combinations

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError

MOVES = ['move_nni', 'move_spr', 'move_nni_n', 'move_spr_n']
ITERATORS = ['iter_nni_n', 'iter_spr_n']


def tree():
    return toytree.tree('((a:1,b:2)AB:7,(c:2,d:1)CD:3,e:4)R;')


def snapshot(t):
    return [(id(n), n.name, repr(n.dist), n.height, n.up, n.children) for n in t]


def splits(t):
    """Read unrooted splits from descendant sets, without topology hashes."""
    all_tips = frozenset(t.get_tip_labels())
    result = set()
    for node in t:
        below = frozenset(node.get_leaf_names())
        above = all_tips - below
        if min(len(below), len(above)) > 1:
            result.add(frozenset((below, above)))
    return frozenset(result)


def check_structure(t):
    assert t.treenode.up is None
    assert not t.is_rooted()
    assert set(t.get_tip_labels()) == set('abcde')
    assert len(set(t)) == t.nnodes
    for node in t:
        assert np.isfinite(node.dist) and node.dist >= 0
        for child in node.children:
            assert child.up is node
            assert node.height - child.height == pytest.approx(child.dist)


def all_five_tip_trees():
    """Every five-tip binary topology consists of two cherries and one tip."""
    results = {}
    for lone in 'abcde':
        others = sorted(set('abcde') - {lone})
        a = others[0]
        for b in others[1:]:
            c, d = sorted(set(others) - {a, b})
            candidate = toytree.tree(f'(({a},{b}),({c},{d}),{lone});')
            results[splits(candidate)] = candidate
    assert len(results) == 15
    return results


def test_nni_exact_distance_all_five_tip_topologies():
    """An NNI replaces one split; derive all distances from that criterion."""
    universe = all_five_tip_trees()
    for start, source in universe.items():
        seen, frontier = {start}, {start}
        for depth in range(1, 5):
            frontier = {
                candidate for current in frontier for candidate in universe
                if len(candidate & current) == 1 and candidate not in seen
            }
            seen |= frontier
            actual = list(source.mod.iter_nni_n(n=depth, order='sorted'))
            assert {splits(t) for t in actual} == frontier
            assert len(actual) == len(frontier)
        assert seen == set(universe)


@pytest.mark.parametrize('method', MOVES)
@pytest.mark.parametrize('rooted', [False, True])
@pytest.mark.parametrize('zero', [False, True])
def test_moves_copy_inplace_and_repeatability(method, rooted, zero):
    """Seeded results are independent copies or atomic in-place replacements."""
    source = tree()
    if rooted:
        source = source.root('a')
    if zero:
        for node in source:
            node._dist = 0
        source._update()
    before = snapshot(source)
    call = getattr(toytree.mod, method)
    result = call(source, seed=12)
    again = call(source, seed=12)
    assert snapshot(source) == before
    assert not set(source) & set(result)
    assert splits(result) == splits(again)
    assert splits(result) != splits(source)
    check_structure(result)
    assert call(source, seed=12, inplace=True) is source
    assert splits(source) == splits(result)
    check_structure(source)


@pytest.mark.parametrize('method', MOVES + ITERATORS)
@pytest.mark.parametrize('bad', [-1, np.inf, np.nan])
def test_bad_lengths_rejected_without_mutation(method, bad):
    """Reject unusable lengths without changing original node objects."""
    source = tree().root('a')
    source[0]._dist = bad
    before = snapshot(source)
    with pytest.raises(ToytreeError, match='finite and non-negative'):
        if method in ITERATORS:
            list(getattr(source.mod, method)())
        else:
            getattr(toytree.mod, method)(source, inplace=True)
    assert snapshot(source) == before


@pytest.mark.parametrize('method', MOVES + ITERATORS)
@pytest.mark.parametrize('newick', ['(a,b,c);', '((a,a),b,c);', '(a,b,c,d,e);', '(((a,b)),c,d,e);'])
def test_unsupported_shapes_and_duplicate_names(method, newick):
    """All public paths reject unsupported positive-move inputs."""
    source = toytree.tree(newick)
    before = snapshot(source)
    with pytest.raises(ToytreeError):
        if method in ITERATORS:
            list(getattr(source.mod, method)())
        else:
            getattr(toytree.mod, method)(source, inplace=True)
    assert snapshot(source) == before


@pytest.mark.parametrize('method', ['move_nni_n', 'move_spr_n'] + ITERATORS)
@pytest.mark.parametrize('n', [-1, 1.5, True])
def test_invalid_depth(method, n):
    """Reject noninteger and negative distances consistently."""
    source = tree().root('a')
    before = snapshot(source)
    with pytest.raises(ToytreeError):
        if method in ITERATORS:
            list(getattr(source.mod, method)(n=n))
        else:
            getattr(source.mod, method)(n=n, inplace=True)
    assert snapshot(source) == before


@pytest.mark.parametrize('method', ITERATORS)
def test_iterator_independence_seed_and_initial_root(method):
    """Root position and iteration order do not change the neighborhood."""
    source = tree()
    before = snapshot(source)
    call = getattr(source.mod, method)
    first = list(call(seed=5))
    repeated = list(call(seed=5))
    assert [splits(t) for t in first] == [splits(t) for t in repeated]
    assert {splits(t) for t in first} == {
        splits(t) for t in getattr(source.root('a').mod, method)(order='sorted')
    }
    node_sets = [set(source)] + [set(t) for t in first]
    assert all(not a & b for a, b in combinations(node_sets, 2))
    for result in first:
        check_structure(result)
    assert snapshot(source) == before


@pytest.mark.parametrize('method', ['move_nni_n', 'move_spr_n'])
def test_zero_depth_and_empty_exact_neighborhood(method):
    """Zero moves only unroot; impossible exact-distance samples fail safely."""
    source = toytree.tree('((a,b),(c,d));')
    before = snapshot(source)
    result = getattr(source.mod, method)(n=0)
    assert splits(result) == splits(source)
    assert not result.is_rooted()
    assert snapshot(source) == before
    with pytest.raises(ToytreeError, match='No valid moved trees'):
        getattr(source.mod, method)(n=2, mode='sample', inplace=True)
    assert snapshot(source) == before


@pytest.mark.parametrize('edge', [-1, 0, True, 1.5, 999])
def test_invalid_edge_preserves_rooted_input(edge):
    """An invalid explicit NNI edge must not leave the input unrooted."""
    source = tree().root('a')
    before = snapshot(source)
    with pytest.raises(ToytreeError, match='internal edge'):
        toytree.mod.move_nni(source, edge=edge, inplace=True)
    assert snapshot(source) == before


@pytest.mark.parametrize('rooted', [False, True])
@pytest.mark.parametrize('inplace', [False, True])
def test_nni_names_only_the_replacement_node(rooted, inplace):
    """Naming identifies the changed node without altering topology or lengths."""
    source = tree()
    if rooted:
        source = source.root('e')
    before = snapshot(source)
    baseline = toytree.mod.move_nni(source, seed=4)
    result = toytree.mod.move_nni(source, seed=4, inplace=inplace, name='NNI')
    assert splits(result) == splits(baseline)
    assert result.nnodes == baseline.nnodes == 8
    named = result.get_nodes('NNI')
    assert len(named) == 1 and not named[0].is_leaf()
    assert np.isnan(named[0].support)
    for actual, expected in zip(result, baseline):
        assert actual.dist == expected.dist
        assert actual.name == ('NNI' if actual is named[0] else expected.name)
    if inplace:
        assert result is source
    else:
        assert snapshot(source) == before
        assert not set(result) & set(source)
    check_structure(result)


def test_nni_name_preserves_existing_positional_arguments():
    """The added keyword does not change the legacy positional call shape."""
    source = tree()
    edge = source.get_nodes('AB')[0].idx
    result = toytree.mod.move_nni(source, edge, 4, False, name='New')
    baseline = toytree.mod.move_nni(source, edge, 4, False)
    assert splits(result) == splits(baseline)
    assert len(result.get_nodes('New')) == 1
    assert '' in [n.name for n in baseline if not n.is_leaf()]


@pytest.mark.parametrize('inplace', [False, True])
@pytest.mark.parametrize('kind', ['name', 'names', 'tuple', 'regex', 'node', 'nodes', 'indices'])
def test_nni_query_selectors_match_legacy_edge(kind, inplace):
    """All query forms select the same incoming edge on an unrooted tree."""
    source = tree()
    selectors = {
        'name': 'AB', 'names': ['a', 'b'], 'tuple': ('a', 'b'),
        'regex': '~^[ab]$', 'node': source.get_nodes('AB')[0],
        'nodes': source.get_nodes('a', 'b'), 'indices': [0, 1],
    }
    baseline = toytree.mod.move_nni(source, edge=source.get_nodes('AB')[0].idx, seed=4)
    before = snapshot(source)
    result = toytree.mod.move_nni(source, edge=selectors[kind], seed=4, inplace=inplace)
    assert splits(result) == splits(baseline)
    assert [n.dist for n in result] == [n.dist for n in baseline]
    if not inplace:
        assert snapshot(source) == before
    check_structure(result)


@pytest.mark.parametrize('side', [('a', 'b'), ('c', 'd', 'e')])
@pytest.mark.parametrize('inplace', [False, True])
def test_nni_queries_track_basal_split_through_unrooting(side, inplace):
    """Either side of the binary root identifies the same unrooted edge."""
    source = tree().root('a', 'b')
    original_split = frozenset((frozenset('ab'), frozenset('cde')))
    before = snapshot(source)
    result = toytree.mod.move_nni(source, edge=side, seed=4, inplace=inplace)
    assert original_split not in splits(result)
    assert len(splits(result) & splits(tree())) == 1
    if not inplace:
        assert snapshot(source) == before
    check_structure(result)


@pytest.mark.parametrize('selector', [[], (), 'R', 'a', ('a', 'e'), (True,), 1.5, 'missing'])
@pytest.mark.parametrize('inplace', [False, True])
def test_invalid_nni_queries_leave_source_unchanged(selector, inplace):
    """Empty, missing, root and terminal selections fail without partial edits."""
    source = tree()
    before = snapshot(source)
    with pytest.raises((ToytreeError, ValueError)):
        toytree.mod.move_nni(source, edge=selector, inplace=inplace)
    assert snapshot(source) == before


@pytest.mark.parametrize('inplace', [False, True])
def test_nni_rejects_foreign_node_selector(inplace):
    """Node objects must belong to the supplied tree, including in-place calls."""
    source = tree()
    foreign = tree().get_nodes('AB')[0]
    before = snapshot(source)
    with pytest.raises((ToytreeError, ValueError)):
        toytree.mod.move_nni(source, edge=foreign, inplace=inplace)
    assert snapshot(source) == before
