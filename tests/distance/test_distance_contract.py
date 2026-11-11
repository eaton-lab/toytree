"""Public distance defaults, strict switches, and overflow regressions."""

import math

import numpy as np
import pytest

import toytree
from toytree.cli._distance_cli import METRICS, QUARTET_SCORES
from toytree.distance._src import quartet_dist
from toytree.utils import ToytreeError


@pytest.fixture
def trees():
    """Return conflicting four-tip trees with ordinary finite lengths."""
    return toytree.tree("((a:1,b:1):1,(c:1,d:1):1);"), toytree.tree(
        "((a:1,c:1):1,(b:1,d:1):1);"
    )


@pytest.mark.parametrize(
    "metric", ["rf", "rfi", "rfg_ms", "rfg_msi", "rfg_spi", "rfg_mci"]
)
def test_raw_defaults_agree(trees, metric):
    """All public RF-family defaults are raw and agree with bound methods."""
    a, b = trees
    name = METRICS[metric]["method"]
    method = getattr(toytree.distance, name)
    assert method(a, b) == method(a, b, normalize=False)
    assert getattr(a.distance, name)(b) == method(a, b)


@pytest.mark.parametrize(
    "metric", ["rf", "rfi", "rfg_ms", "rfg_msi", "rfg_spi", "rfg_mci"]
)
@pytest.mark.parametrize("value", ["false", 0, 1, None, [], lambda x: x])
def test_boolean_normalization(trees, metric, value):
    """Truthiness never changes the requested normalization semantics."""
    with pytest.raises(TypeError, match="Boolean"):
        getattr(trees[0].distance, METRICS[metric]["method"])(trees[1], normalize=value)


@pytest.mark.parametrize("metric", list(QUARTET_SCORES))
@pytest.mark.parametrize("newick", ["((a,b),(c,d));", "(a,b,c,d);", "(a,b,c);"])
def test_single_quartet_parity(metric, newick):
    """Scalar and Series scores agree, including undefined ratios and complements."""
    tree = toytree.tree(newick)
    for sim in [False, True, np.bool_(False), np.bool_(True)]:
        scalar = tree.distance.get_treedist_quartet(tree, metric, sim)
        public = toytree.distance.get_treedist_quartet(tree, tree, metric, sim)
        series = tree.distance.get_treedist_quartets(tree, sim)
        np.testing.assert_equal(scalar, series[metric])
        np.testing.assert_equal(scalar, public)
    assert set(QUARTET_SCORES) == set(quartet_dist.QUARTET_METRICS)


@pytest.mark.parametrize("value", ["false", 0, 1, None, []])
def test_boolean_similarity(trees, value):
    """Both quartet interfaces reject non-Boolean similarity arguments."""
    for name in ["get_treedist_quartet", "get_treedist_quartets"]:
        with pytest.raises(TypeError, match="Boolean"):
            getattr(trees[0].distance, name)(trees[1], similarity=value)


@pytest.mark.parametrize("metric", [None, "", "missing", [], 1])
def test_bad_quartet_metric_does_not_enumerate(trees, metric, monkeypatch):
    """Invalid score names fail before any expensive enumeration."""

    def fail(*args):
        pytest.fail("enumerated invalid request")

    monkeypatch.setattr(quartet_dist, "get_quartet_comparison", fail)
    with pytest.raises(ValueError, match="metric"):
        trees[0].distance.get_treedist_quartet(trees[1], metric)


def test_aggregation_and_norm_overflow():
    """Finite edges cannot silently produce an infinite split or distance."""
    basal = toytree.tree("((a:1,b:1):1e308,(c:1,d:1):1e308);")
    unary = toytree.tree("(((a:1,b:1):1e308):1e308,c:1,d:1);")
    for tree in [basal, unary]:
        before = [(n.dist, n.up, n.children) for n in tree]
        with pytest.raises(ToytreeError, match="Combined split length"):
            tree.distance.get_treedist_kf_branch_score(tree)
        assert [(n.dist, n.up, n.children) for n in tree] == before
        assert tree.distance.get_treedist_rf(tree) == 0
    large = toytree.tree("(a:1e308,b:1e308,c:1e308,d:1e308);")
    zero = toytree.tree("(a:0,b:0,c:0,d:0);")
    with pytest.raises(ToytreeError, match="Branch score"):
        large.distance.get_treedist_kf_branch_score(zero)
    assert large.distance.get_treedist_kf_branch_score(large) == 0


def test_finite_large_norm_and_root_stems():
    """Stable norm calculation handles square overflow and excludes stems."""
    a = toytree.tree("(a:1e200,b:1e200,c:1e200):1e308;")
    b = toytree.tree("(a:0,b:0,c:0):1;")
    value = a.distance.get_treedist_kf_branch_score(b)
    assert value == pytest.approx(math.sqrt(3) * 1e200)
    assert math.isfinite(value)
    a[0]._dist = float("inf")
    with pytest.raises(ToytreeError, match="finite"):
        a.distance.get_treedist_kf_branch_score(b)
    assert a.distance.get_treedist_rf(b) == 0
