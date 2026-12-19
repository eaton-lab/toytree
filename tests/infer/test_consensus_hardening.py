"""Independent invariants and regression cases for consensus inference."""

import itertools

import numpy as np
import pytest

import toytree
from toytree.infer import consensus_features, consensus_tree


def split_lengths(tree):
    """Delete each edge and traverse its component, without clade helpers."""
    result = {}
    all_tips = set(tree.get_tip_labels())
    for node in tree[:-1]:
        seen = {node.up}
        stack = [node]
        names = set()
        while stack:
            cur = stack.pop()
            if cur in seen:
                continue
            seen.add(cur)
            if cur.is_leaf():
                names.add(cur.name)
            stack.extend(cur.children)
            if cur.up is not None:
                stack.append(cur.up)
        other = all_tips - names
        if names and other:
            key = tuple(sorted((tuple(sorted(names)), tuple(sorted(other)))))
            result[key] = result.get(key, 0.0) + node.dist
    return result


@pytest.mark.parametrize(
    "newick",
    [
        "a;",
        "(a:1,b:2);",
        "(a:1,b:2,c:3);",
        "(((a:1,b:1):2):3,c:1,d:1);",
        "(((a:1,b:1):2,c:3):1);",
    ],
)
def test_single_input_preserves_tips_splits_and_lengths(newick):
    """Single input preserves tips splits and lengths."""
    tree = toytree.tree(newick)
    before = tree.write()
    result = consensus_tree([tree])
    assert sorted(result.get_tip_labels()) == sorted(tree.get_tip_labels())
    assert split_lengths(result) == pytest.approx(split_lengths(tree))
    assert tree.write() == before
    assert result.treenode.dist == 0
    assert all(0 <= n.support <= 1 for n in result if np.isfinite(n.support))
    for n in result:
        for child in n.children:
            assert child.up is n
            assert n.height - child.height == pytest.approx(child.dist)


@pytest.mark.parametrize(
    "value", [np.nan, np.inf, -np.inf, -0.1, 1.1, True, "0.5", None]
)
def test_invalid_threshold(value):
    """Invalid threshold."""
    with pytest.raises((ValueError, TypeError)):
        consensus_tree([toytree.tree("(a,b,c);")], value)


@pytest.mark.parametrize("value", [-1.0, np.nan, np.inf])
def test_invalid_lengths(value):
    """Invalid lengths."""
    tree = toytree.tree("(a,b,c);")
    tree[0]._dist = value
    with pytest.raises(ValueError):
        consensus_tree([tree])


def test_split_mapping_combines_basal_lengths_and_does_not_modify_geometry():
    """Split mapping combines basal lengths and does not modify geometry."""
    source = toytree.tree("((a:1,b:1):3,(c:1,d:1):5);")
    target = consensus_tree([source])
    result = consensus_features(target, [source], edge_features="dist")
    node = result.get_mrca_node("a", "b")
    assert node.dist_mean == 8
    assert result.write() == target.write()
    rerooted = source.root("a")
    mapped = consensus_features(target, [rerooted], edge_features="dist")
    assert mapped.get_mrca_node("a", "b").dist_mean == 8


def test_conditional_maps_own_tip_edges_and_is_root_invariant():
    """Conditional maps own tip edges and is root invariant."""
    source = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    for s in [source, source.root("a"), source.root("c")]:
        result = consensus_features(source, [s], edge_features="dist", conditional=True)
        for name, length in [("a", 1), ("b", 2), ("c", 4), ("d", 5)]:
            assert result.get_nodes(name)[0].dist_mean == length
            assert result.get_nodes(name)[0].dist_count == 1


def test_missing_summaries_and_support_are_refreshed():
    """Missing summaries and support are refreshed."""
    target = toytree.tree("((a:1,b:1)0.9:1,c:1,d:1);").set_node_data(
        "dist_mean", default=99
    )
    source = toytree.tree("((a:1,c:1):1,b:1,d:1);")
    result = consensus_features(target, [source], edge_features="dist")
    node = result.get_mrca_node("a", "b")
    assert node.support == 0
    assert np.isnan(node.dist_mean)
    assert node.dist_count == 0
    assert target.get_mrca_node("a", "b").dist_mean == 99


def test_ultrametric_automatically_adds_height():
    """Ultrametric automatically adds height."""
    source = toytree.tree("((a:1,b:1):2,(c:2,d:2):1);")
    result = consensus_features(source, [source], ultrametric=True)
    assert result.get_mrca_node("a", "b").height_mean == 1
    assert result[-1].height_mean == 3
    assert split_lengths(result) == split_lengths(source)
    assert all(np.isnan(n.support) for n in source)


def test_frequencies_thresholds_and_input_order():
    """Frequencies thresholds and input order."""
    a = toytree.tree("((a,b),c,d);")
    b = toytree.tree("((a,c),b,d);")
    star = toytree.tree("(a,b,c,d);")
    for trees in itertools.permutations([a, a, b]):
        result = consensus_tree(trees, 0.5)
        assert result.get_mrca_node("a", "b").support == pytest.approx(2 / 3)
        assert len(split_lengths(result)) == 5
        assert len(split_lengths(consensus_tree(trees, 1))) == 4
    assert len(split_lengths(consensus_tree([a, b], 0.5))) == 4
    assert len(split_lengths(consensus_tree([a, star], 0.5))) == 5
    assert len(split_lengths(consensus_tree([a, star], 0.50001))) == 4


@pytest.mark.parametrize(
    "sources",
    [
        [],
        ["(a,b);"],
        [toytree.tree("(a,a,b);")],
        [toytree.tree("(,b,c);")],
        [toytree.tree("(a,b,c);"), toytree.tree("(a,b,d);")],
    ],
)
def test_invalid_sources(sources):
    """Invalid sources."""
    with pytest.raises((ValueError, TypeError)):
        consensus_tree(sources)


def test_conditional_changes_counts_not_values():
    """Conditional changes counts not values."""
    a = toytree.tree("((a:1,b:2):3,c:4,d:5);")
    b = toytree.tree("((a:6,c:7):8,b:9,d:10);")
    unconditional = consensus_features(a, [a, b], edge_features="dist")
    conditional = consensus_features(a, [a, b], edge_features="dist", conditional=True)
    assert unconditional.get_nodes("a")[0].dist_mean == 3.5
    assert unconditional.get_nodes("a")[0].dist_count == 2
    assert conditional.get_nodes("a")[0].dist_mean == 1
    assert conditional.get_nodes("a")[0].dist_count == 1


def test_mapping_metadata_conflicts_are_not_summed():
    """Mapping metadata conflicts are not summed."""
    tree = toytree.tree("((a:1,b:1):3,(c:1,d:1):5);")
    for child, value in zip(tree.treenode.children, [2.0, 4.0]):
        child.rate = value
    tree.edge_features.add("rate")
    before = [(n.idx, n.dist, getattr(n, "rate", None)) for n in tree]
    with pytest.raises(ValueError, match="ambiguous"):
        consensus_features(tree, [tree], edge_features="rate")
    assert before == [(n.idx, n.dist, getattr(n, "rate", None)) for n in tree]


def test_numeric_summaries_counts_population_std_and_missing():
    """Numeric summaries counts population std and missing."""
    trees = [toytree.tree("((a,b),c,d);") for _ in range(5)]
    for tree, value in zip(trees, [1, 3, None, np.nan, "unknown"]):
        tree.get_mrca_node("a", "b").rate = value
    result = consensus_features(trees[0], iter(trees), features="rate")
    n = result.get_mrca_node("a", "b")
    assert (
        n.rate_mean,
        n.rate_median,
        n.rate_std,
        n.rate_min,
        n.rate_max,
        n.rate_range,
        n.rate_count,
    ) == (2, 2, 1, 1, 3, 2, 2)
    assert result.get_nodes("c")[0].rate_count == 0
    assert np.isnan(result.get_nodes("c")[0].rate_mean)


def test_generator_wrappers_stems_and_rotation():
    """Generator wrappers stems and rotation."""
    trees = [toytree.tree("((a:1,b:1):2,c:3,d:4);") for _ in range(3)]
    trees[1][-1]._dist = 100
    trees[2] = trees[2].mod.rotate_node("a", "b")
    a = consensus_tree(iter(trees))
    b = toytree.mtree(trees).get_consensus_tree()
    assert split_lengths(a) == split_lengths(b)
    assert a[-1].dist == 0
    for method in [
        lambda: consensus_features(a, trees, edge_features="dist", conditional=False),
        lambda: toytree.mtree(trees).get_consensus_features(
            a, edge_features=["dist"], conditional=False
        ),
    ]:
        assert method().get_mrca_node("a", "b").dist_mean == 2


@pytest.mark.parametrize("features", [[""], [None], [1], 42])
def test_bad_feature_names(features):
    """Bad feature names."""
    tree = toytree.tree("(a,b,c);")
    with pytest.raises((ValueError, TypeError)):
        consensus_features(tree, [tree], features=features)


@pytest.mark.parametrize("nw", ["((a:1,b:2):1,c:1);", "(a:1,b:1,c:1);"])
def test_ultrametric_rejects_invalid_sources(nw):
    """Ultrametric rejects invalid sources."""
    tree = toytree.tree(nw)
    with pytest.raises(ValueError):
        consensus_features(tree, [tree], ultrametric=True)


def test_invalid_target_and_duplicate_names():
    """Invalid target and duplicate names."""
    source = toytree.tree("(a,b,c);")
    for target in ["not a tree", toytree.tree("(a,a,b,c);"), toytree.tree("(a,b,d);")]:
        with pytest.raises((ValueError, TypeError)):
            consensus_features(target, [source], edge_features="dist")


def test_two_tip_feature_mapping_and_single_tip():
    """Two tip feature mapping and single tip."""
    source = toytree.tree("(a:1,b:3);")
    target = consensus_tree([source])
    result = consensus_features(
        target, [source], edge_features="dist", conditional=True
    )
    assert [(n.dist_mean, n.dist_count) for n in result[:2]] == [(2, 1), (2, 1)]
    one = toytree.tree("a;").set_node_data("rate", default=2)
    assert consensus_features(one, [one], features="rate")[0].rate_mean == 2


def test_independent_split_frequency_oracle():
    """Independent split frequency oracle."""
    trees = [
        toytree.tree(n)
        for n in [
            "((a,b),(c,d),e);",
            "((a,b),(c,d),e);",
            "((a,c),(b,d),e);",
            "((a,b),c,d,e);",
            "(a,b,c,d,e);",
        ]
    ]
    counts = {}
    lengths = {}
    for tree in trees:
        for split, length in split_lengths(tree).items():
            counts[split] = counts.get(split, 0) + 1
            lengths.setdefault(split, []).append(length)
    for threshold in [0.5, 0.7, 1.0]:
        result = consensus_tree(trees, threshold)
        expected = {k for k, v in counts.items() if v / len(trees) >= threshold}
        assert set(split_lengths(result)) == expected
        for node in result[:-1]:
            # Identify its edge via the independent deletion oracle after marking
            # only this edge. This also avoids relying on canonical clade orientation.
            copy = result.copy()
            for n in copy:
                n._dist = float(n.idx == node.idx)
            key = next(k for k, v in split_lengths(copy).items() if v == 1)
            assert node.dist_mean == pytest.approx(np.mean(lengths[key]))
            assert node.dist_count == counts[key]
            if not node.is_leaf():
                assert node.support == counts[key] / len(trees)


def test_collapsed_tree_and_large_finite_summaries():
    """Zero lengths and large finite numeric features remain usable."""
    trees = [toytree.tree("((a:0,b:0):0,c:0,d:0);") for _ in range(2)]
    for tree, value in zip(trees, [1e200, 3e200]):
        tree.get_mrca_node("a", "b").value = value
    consensus = consensus_tree(trees)
    assert all(n.dist == n.height == 0 for n in consensus)
    mapped = consensus_features(consensus, trees, features="value")
    node = mapped.get_mrca_node("a", "b")
    assert node.value_mean == pytest.approx(2e200)
    assert node.value_std == pytest.approx(1e200)
    assert node.value_median == pytest.approx(2e200)


def test_unary_root_frequency_and_rooted_clade_counts():
    """Unary full-set edges never count as extra tree observations."""
    from toytree.infer.src.trees.consensus import get_clade_frequencies

    source = toytree.tree("(((a:1,b:1):2,c:3):1);")
    frequencies = get_clade_frequencies([source])
    assert all(d["freq"] == 1 for d in frequencies.values())
    rooted = toytree.tree("((a:1,b:1):2,(c:2,d:2):1);")
    mapped = consensus_features(rooted, [rooted, rooted], ultrametric=True)
    assert mapped.get_mrca_node("a", "b").height_count == 2
    assert mapped.get_mrca_node("c", "d").support == 1
    assert mapped.treenode.height_count == 2
