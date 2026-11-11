"""Shared public fit validation and atomic tip-extension regression checks."""

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError

METHODS = ["clock", "discrete", "relaxed", "uncorrelated_lognormal", "correlated"]


def call(tree, method, dispatch, **kwargs):
    """Call."""
    opts = (
        {"ncategories": 1}
        if method == "discrete"
        else {"lam": 0.5}
        if method not in {"clock", "discrete"}
        else {}
    )
    opts.update(kwargs)
    if dispatch:
        return tree.mod.edges_make_ultrametric(method, **opts)
    return getattr(tree.mod, f"edges_make_ultrametric_{method}")(**opts)


@pytest.mark.parametrize("dispatch", [False, True])
@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize(
    "key,value",
    [
        ("nstarts", 0),
        ("nstarts", 1.5),
        ("ncores", 0),
        ("ncores", True),
        ("max_iter", 1.5),
        ("max_fun", -1),
        ("max_refine", -1),
        ("seed", -1),
        ("seed", True),
        ("full", "no"),
        ("inplace", 1),
        ("max_iter", np.bool_(True)),
    ],
)
def test_public_controls_reject_coercion(method, dispatch, key, value):
    """Public controls reject coercion."""
    tree = toytree.tree("(a:1,b:2);")
    before = tree.write()
    with pytest.raises(ToytreeError, match=key):
        call(tree, method, dispatch, **{key: value})
    assert tree.write() == before


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("dispatch", [False, True])
def test_single_tip_clear_error(method, dispatch):
    """Single tip clear error."""
    with pytest.raises(ToytreeError, match="at least two tips"):
        call(toytree.tree("a:7;"), method, dispatch)


def test_numpy_integers_and_booleans():
    """Numpy integers and booleans."""
    fit = toytree.tree("(a:1,b:2);").mod.edges_make_ultrametric(
        "clock",
        full=np.bool_(True),
        inplace=np.bool_(False),
        nstarts=np.int64(1),
        ncores=np.int32(1),
        seed=np.int64(0),
        max_refine=np.int64(0),
    )
    assert fit["fit_usable"]


@pytest.mark.parametrize(
    "cal", [[], 3, {"a": True}, {-1: (False, 1)}, {-1: "12"}, {-1: (1, float("inf"))}]
)
def test_invalid_calibration_values(cal):
    """Invalid calibration values."""
    with pytest.raises((ToytreeError, ValueError)):
        toytree.tree("(a:1,b:2);").mod.edges_make_ultrametric("clock", calibrations=cal)


@pytest.mark.parametrize("inplace", [True, False])
def test_extension_geometry_preserves_data(inplace):
    """Extension geometry preserves data."""
    tree = toytree.tree("(((a:1,b:2)X:1):1,c:1,d:4)ROOT:9;")
    tree[4].x = ("a", None)
    before = tree.copy()
    out = tree.mod.edges_extend_tips_to_align(inplace=inplace)
    assert (out is tree) == inplace
    assert out.get_tip_labels() == before.get_tip_labels()
    assert out.is_ultrametric()
    assert out.treenode.dist == 9
    for old, new in zip(before, out):
        assert [n.idx for n in old.children] == [n.idx for n in new.children]
        if old.is_leaf():
            assert new.dist == old.dist + old.height
        else:
            assert new.dist == old.dist
    assert out[4].x == ("a", None)


@pytest.mark.parametrize("bad", [-1, float("nan"), float("inf"), 1e308])
def test_extension_failure_atomic(bad):
    """Extension failure atomic."""
    tree = toytree.tree("((a:1,b:2):1,c:2);")
    tree[3]._dist = bad
    tree[0]._dist = 1e308
    # Do not recompute cached heights: validation must inspect actual paths.
    old = [(n.dist, n.height) for n in tree]
    with pytest.raises(ToytreeError):
        tree.mod.edges_extend_tips_to_align(inplace=True)
    for node, (dist, height) in zip(tree, old):
        assert node.dist == dist or (np.isnan(node.dist) and np.isnan(dist))
        assert node.height == height


def test_single_tip_extension_and_multifurcating_fit():
    """Single tip extension and multifurcating fit."""
    assert toytree.tree("a:7;").mod.edges_extend_tips_to_align().write() == "a:7;"
    tree = toytree.tree("(a:1,b:2,c:3):7;")
    fit = tree.mod.edges_make_ultrametric("clock", full=True)
    assert fit["fit_usable"]
    assert fit["tree"].is_ultrametric()
    assert fit["tree"].treenode.dist == 7
    assert len(fit["tree"].treenode.children) == 3
