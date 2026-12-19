"""Independent metric, scoring, and mutation checks for rooting."""

import itertools

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

import toytree
from toytree.utils import ToytreeError


def metric(tree):
    """Return tip distances in an order independent of node indices."""
    names = sorted(tree.get_tip_labels())
    return np.array(
        [[tree.distance.get_node_distance(a, b) for b in names] for a in names]
    )


def split(node, tree):
    """Identify an undirected edge by its two named tip sets."""
    a = tuple(sorted(node.get_leaf_names()))
    b = tuple(sorted(set(tree.get_tip_labels()) - set(a)))
    return min((a, b), (b, a))


@pytest.mark.parametrize("method", ["root_on_midpoint", "root_on_balanced_midpoint"])
@pytest.mark.parametrize(
    "newick",
    ["((a:1,b:2):3,c:4,d:5);", "((a:0,b:2):0,c:1,d:4);", "((a:2,b:2):1,(c:1,d:3):2);"],
)
def test_center_radius_and_metric(method, newick):
    """Check the tree-center radius against the independent diameter bound."""
    tree = toytree.tree(newick)
    before = metric(tree)
    result = getattr(tree.mod, method)()
    radius = max(
        result.distance.get_node_distance(n, result.treenode)
        for n in result[: result.ntips]
    )
    assert radius == pytest.approx(before.max() / 2)
    np.testing.assert_allclose(metric(result), before)
    assert result is not tree
    assert tree.write() == toytree.tree(newick).write()


@pytest.mark.parametrize("value", [-1, np.nan, np.inf, 99, True])
def test_bad_root_distance_is_atomic(value):
    """Reject an invalid distance before altering pointers."""
    tree = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    before = tree.write()
    with pytest.raises(ToytreeError):
        tree.root("a", root_dist=value, inplace=True)
    assert tree.write() == before


def test_existing_root_can_move_and_copy_unroot():
    """Move along a basal split and preserve copy semantics on a no-op."""
    tree = toytree.tree("((a:1,b:2):3,(c:1,d:1):2);")
    before = metric(tree)
    moved = tree.root("a", "b", root_dist=0)
    assert moved.get_mrca_node("a", "b").dist == 0
    np.testing.assert_allclose(metric(moved), before)
    unrooted = tree.unroot()
    assert unrooted.unroot() is not unrooted


@pytest.mark.parametrize(
    "method",
    [
        "root_on_midpoint",
        "root_on_balanced_midpoint",
        "root_on_minimal_ancestor_deviation",
    ],
)
def test_uninformative_and_negative_lengths_atomic(method):
    """Reject uninformative or negative metrics without mutation."""
    for newick in ["((a:0,b:0):0,c:0,d:0);", "((a:1,b:2):3,c:4,d:5);"]:
        tree = toytree.tree(newick)
        if "a:1" in newick:
            tree[0]._dist = -1
        before = tree.write()
        with pytest.raises(ToytreeError):
            getattr(tree.mod, method)(inplace=True)
        assert tree.write() == before


@pytest.mark.parametrize(
    "method,param",
    [
        ("root_on_balanced_midpoint", "tolerance"),
        ("root_on_minimal_ancestor_deviation", "min_dist"),
    ],
)
@pytest.mark.parametrize("value", [0, -1, np.nan, np.inf, True, "bad"])
def test_bad_tolerance(method, param, value):
    """Reject invalid numerical controls."""
    tree = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    with pytest.raises(ToytreeError):
        getattr(tree.mod, method)(**{param: value})


def test_mad_against_independent_rooted_pair_objective():
    """Compare all scores with explicitly rooted pairwise deviations."""
    tree = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    result, stats = tree.mod.root_on_minimal_ancestor_deviation(return_stats=True)
    observed = {split(n, result): n.MAD for n in result[:-1]}
    minima = []
    for edge in tree[:-1]:

        def objective(position):
            rooted = tree.root(edge.idx, root_dist=position)
            deviations = []
            for a, b in itertools.combinations(sorted(tree.get_tip_labels()), 2):
                mrca = rooted.get_mrca_node(a, b)
                da = rooted.distance.get_node_distance(a, mrca)
                db = rooted.distance.get_node_distance(b, mrca)
                deviations.append(((da - db) / (da + db)) ** 2)
            return np.sqrt(np.mean(deviations))

        opt = minimize_scalar(
            objective, bounds=(0, edge.dist), method="bounded", options={"xatol": 1e-12}
        )
        expected = min(objective(0), objective(edge.dist), opt.fun)
        minima.append(expected)
        assert observed[split(edge, tree)] == pytest.approx(expected, abs=1e-8)
    assert stats["minimal_ancestor_deviation"] == pytest.approx(min(minima), abs=1e-8)
    np.testing.assert_allclose(metric(result), metric(tree))


def test_mad_failure_and_degeneracy():
    """Handle unsupported degree and zero branches explicitly."""
    tree = toytree.tree("(a:1,b:1,c:1,d:1);")
    before = tree.write()
    # A root multifurcation represents an unrooted tree, but degree four
    # cannot be handled by the binary MAD scoring algorithm.
    with pytest.raises(ToytreeError):
        tree.mod.root_on_minimal_ancestor_deviation(inplace=True)
    assert tree.write() == before
    zero = toytree.tree("((a:0,b:0):1,c:1,d:1);")
    result, stats = zero.mod.root_on_minimal_ancestor_deviation(return_stats=True)
    assert all(np.isfinite(v) for v in stats.values())
    np.testing.assert_allclose(metric(result), metric(zero))


def test_declared_edge_features_follow_splits():
    """Track tags by unrooted bipartition through repeated rerooting."""
    tree = toytree.tree("((a:1,b:1):2,c:3,d:4);")
    for n in tree[:-1]:
        n.tag = "|".join(split(n, tree)[0])
    tree.edge_features |= {"tag"}
    expected = {split(n, tree): n.tag for n in tree[:-1]}
    for name in ["a", "c", "d"]:
        tree = tree.root(name).unroot()
        assert {split(n, tree): n.tag for n in tree[:-1]} == expected


def test_dlc_hand_counts_and_weighted_scores():
    """Check a hand-reconciled duplication and equal-cost candidates."""
    species = toytree.tree("((A,B),C);")
    genes = toytree.tree("(((a1,a2),b1),c1);")
    imap = {"a1": "A", "a2": "A", "b1": "B", "c1": "C"}
    result, stats = genes.mod.root_on_minimal_dlc(
        species, imap, return_stats=True, weight_coalescences=2
    )
    assert stats["best_counts"] == {"duplications": 1, "losses": 0, "coalescences": 0}
    table = stats["score_table"]
    np.testing.assert_allclose(
        table.score, 3 * table.duplications + table.losses + 2 * table.coalescences
    )
    assert stats["best_score"] == 3
    np.testing.assert_allclose(metric(result), metric(genes))
    tied, data = genes.mod.root_on_minimal_dlc(
        species,
        imap,
        return_stats=True,
        store_scores=True,
        weight_duplications=0,
        weight_losses=0,
    )
    assert data["n_tied_best"] == data["n_candidates"]
    assert all(
        n.DLC_root_prob == pytest.approx(1 / data["n_candidates"]) for n in tied[:-1]
    )


def test_dlc_bad_mapping_atomic():
    """Reject incomplete species assignments before mutation."""
    genes = toytree.tree("((a,b),c);")
    before = genes.write()
    with pytest.raises((ToytreeError, ValueError)):
        genes.mod.root_on_minimal_dlc(
            toytree.tree("((A,B),C);"), {"a": "A"}, inplace=True
        )
    assert genes.write() == before


@pytest.mark.parametrize(
    "method",
    [
        "root_on_midpoint",
        "root_on_balanced_midpoint",
        "root_on_minimal_ancestor_deviation",
    ],
)
def test_inference_reroot_invariance_and_inplace(method):
    """Initial orientation must not alter the inferred metric or score."""
    base = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    first = getattr(base.mod, method)()
    for name in ["a", "b", "c", "d"]:
        starting = base.root(name)
        result = getattr(starting.mod, method)(inplace=True)
        assert result is starting
        np.testing.assert_allclose(metric(result), metric(base))
        # Root-to-named-tip distances define the root position independently
        # of node indices, child ordering, and the inserted root's name.
        got = [
            result.distance.get_node_distance(x, result.treenode)
            for x in sorted(base.get_tip_labels())
        ]
        expected = [
            first.distance.get_node_distance(x, first.treenode)
            for x in sorted(base.get_tip_labels())
        ]
        np.testing.assert_allclose(got, expected, atol=1e-10)


def test_multitree_failed_inplace_is_atomic():
    """An invalid later member must leave the entire collection unchanged."""
    trees = toytree.mtree(["((a,b),c,d);", "((a,c),b,d);"])
    before = [t.write() for t in trees]
    with pytest.raises(ToytreeError):
        trees.root("a", "b", inplace=True)
    assert [t.write() for t in trees] == before


@pytest.mark.parametrize(
    "method", ["root_on_minimal_dlc", "root_on_minimal_ancestor_deviation"]
)
def test_extra_features_and_failed_weights(method):
    """Declared branch tags survive inference, including basal-edge collapse."""
    tree = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    for node in tree[:-1]:
        node.tag = str(split(node, tree))
    tree.edge_features.add("tag")
    tree = tree.root("a")
    if method == "root_on_minimal_dlc":
        result = tree.mod.root_on_minimal_dlc(toytree.tree("((a,b),(c,d));"))
    else:
        result = tree.mod.root_on_minimal_ancestor_deviation()
    for node in result[:-1]:
        assert node.tag == str(split(node, result))


def test_invalid_root_selection_preserves_feature_registry():
    """Even feature registration must wait until validation succeeds."""
    tree = toytree.tree("((a,b),c,d);")
    features = tree.edge_features.copy()
    before = tree.write()
    with pytest.raises(ToytreeError):
        tree.root(tree.treenode, edge_features=["tag"], inplace=True)
    assert tree.edge_features == features
    assert tree.write() == before
