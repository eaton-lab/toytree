"""Independent graph, split, quartet, and assignment checks for distances."""

import itertools
import math

import numpy as np
import pytest

import toytree
from toytree.distance._src import treedist_utils as u
from toytree.distance._src.quartet_dist import QUARTET_METRICS, get_quartet_comparison
from toytree.utils import ToytreeError

SHAPES = [
    "a;",
    "(a:0,b:2);",
    "(a:1,b:2,c:0);",
    "((a:1,b:2)AB:3,(c:0,d:4)CD:2)R:7;",
    "(((a:1)U:2,b:0)AB:3,c:4,d:2)R:8;",
    "(a:0,b:0,c:0);",
]
METRICS = ["rf", "rfi", "rfg_ms", "rfg_msi", "rfg_spi", "rfg_mci", "kf_branch_score"]


def graph(tree):
    """Build an undirected adjacency list independently of distance methods."""
    adj = {n.idx: [] for n in tree}
    for n in tree[:-1]:
        adj[n.idx].append((n.up.idx, n.dist))
        adj[n.up.idx].append((n.idx, n.dist))
    return adj


def paths(tree, start):
    """Enumerate unique paths and their lengths by graph traversal."""
    result = {start: ([start], 0.0)}
    stack = [start]
    adj = graph(tree)
    while stack:
        v = stack.pop()
        for w, length in adj[v]:
            if w not in result:
                path, distance = result[v]
                result[w] = (path + [w], distance + length)
                stack.append(w)
    return result


def split_map(tree):
    """Delete each edge and flood-fill one component; no bipartition API."""
    adj = graph(tree)
    labels = set(tree.get_tip_labels())
    result = {}
    for n in tree[:-1]:
        seen = {n.up.idx}
        stack = [n.idx]
        side = set()
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v)
            if tree[v].is_leaf():
                side.add(tree[v].name)
            stack.extend(w for w, _ in adj[v] if w not in seen)
        other = labels - side
        if side and other:
            key = tuple(sorted([tuple(sorted(side)), tuple(sorted(other))]))
            result[key] = result.get(key, 0.0) + n.dist
    return result


@pytest.mark.parametrize("newick", SHAPES)
@pytest.mark.parametrize("topology", [False, True])
def test_node_graph_oracle(newick, topology):
    """Compare every node pair and targeted search with graph traversal."""
    t = toytree.tree(newick)
    snapshot = [(n.name, n.dist, n.height, n.up, n.children) for n in t]
    matrix = t.distance.get_node_distance_matrix(topology_only=topology)
    for n in t:
        reference = paths(t, n.idx)
        expected = {
            idx: len(p) - 1 if topology else d for idx, (p, d) in reference.items()
        }
        for idx, (path, _) in reference.items():
            assert [i.idx for i in t.distance.get_node_path(n, idx)] == path
            assert list(t.distance.iter_node_path(n, idx)) == list(
                t.distance.get_node_path(n, idx)
            )
            assert t.distance.get_node_distance(n, idx, topology) == pytest.approx(
                expected[idx]
            )
            assert matrix[n.idx, idx] == pytest.approx(expected[idx])
        for descendants in [False, True]:
            allowed = {i.idx for i in n.traverse()} if descendants else set(expected)
            best = min(allowed, key=lambda idx: (-expected[idx], idx))
            assert t.distance.get_farthest_node(n, topology, descendants).idx == best
            assert (
                t.distance.get_farthest_node_distance(n, topology, descendants)
                == expected[best]
            )
        ds = t.distance.get_descendant_dists(n, topology)
        assert ds == dict(t.distance.iter_descendant_dists(n, topology))
        assert {v.idx: d for v, d in ds.items()} == {
            i.idx: expected[i.idx] for i in n.traverse()
        }
    np.testing.assert_equal(
        t.distance.get_node_distance_matrix(topology, True).values, matrix
    )
    np.testing.assert_equal(
        t.distance.get_tip_distance_matrix(topology), matrix[: t.ntips, : t.ntips]
    )
    np.testing.assert_equal(
        t.distance.get_internal_node_distance_matrix(topology),
        matrix[t.ntips :, t.ntips :],
    )
    assert snapshot == [(n.name, n.dist, n.height, n.up, n.children) for n in t]


@pytest.mark.parametrize("query", ["~a|b", "missing", None])
def test_ambiguous_endpoints(query):
    """Reject missing, multiple, and foreign endpoint selections."""
    t = toytree.tree("(a:1,b:2,c:1);")
    for method in ["get_node_path", "get_node_distance"]:
        with pytest.raises((ToytreeError, ValueError)):
            getattr(t.distance, method)(query, "a")
    if query is not None:
        with pytest.raises((ToytreeError, ValueError)):
            t.distance.get_descendant_dists(query)
    with pytest.raises(ToytreeError):
        t.distance.get_node_distance(t.copy()[0], "a")


@pytest.mark.parametrize("bad", [-1, float("nan"), float("inf")])
def test_bad_lengths(bad):
    """Reject invalid weighted lengths without constraining topology-only calls."""
    t = toytree.tree("(a:1,b:2,c:1);")
    t[0]._dist = bad
    for fn in [
        lambda: t.distance.get_node_distance("a", "b"),
        lambda: t.distance.get_node_distance_matrix(),
        lambda: t.distance.get_farthest_node("b"),
        lambda: t.distance.get_descendant_dists(),
        lambda: t.distance.get_treedist_kf_branch_score(t),
    ]:
        with pytest.raises(ToytreeError):
            fn()
    assert t.distance.get_node_distance("a", "b", topology_only=True) == 2
    assert np.isfinite(t.distance.get_node_distance_matrix(topology_only=True)).all()
    assert t.distance.get_treedist_rf(t) == 0


@pytest.mark.parametrize("metric", METRICS)
@pytest.mark.parametrize("other", ["((a,b),(c,e));", "((a,a),(c,d));", "((a,b),(c,));"])
def test_tip_validation(metric, other):
    """Require unique matching nonempty tip names for tree comparisons."""
    a = toytree.tree("((a,b),(c,d));")
    b = toytree.tree(other)
    with pytest.raises(ToytreeError):
        getattr(a.distance, "get_treedist_" + metric)(b)
    with pytest.raises(ToytreeError):
        a.distance.get_treedist_quartets(b)


@pytest.mark.parametrize("a", SHAPES)
def test_branch_score_root_and_unary(a):
    """Check split ownership, rescaling, and rooting against deleted-edge maps."""
    t = toytree.tree(a)
    other = t.copy()
    for n in other[:-1]:
        n._dist *= 2
    other._update()
    m = split_map(t)
    assert t.distance.get_treedist_kf_branch_score(other) == pytest.approx(
        math.sqrt(sum(v * v for v in m.values()))
    )
    if t.ntips > 2:
        rooted = t.root(t[0].name)
        assert t.distance.get_treedist_kf_branch_score(rooted) == pytest.approx(0)
        assert t.distance.get_treedist_rf(rooted) == 0


@pytest.mark.parametrize("metric", ["rf", "rfi", "rfg_msi", "rfg_spi", "rfg_mci"])
def test_empty_splits_and_unmatched(metric):
    """Retain unmatched information and define empty-set distances."""
    star = toytree.tree("(a,b,c,d);")
    binary = toytree.tree("((a,b),(c,d));")
    f = getattr(star.distance, "get_treedist_" + metric)
    assert f(star, normalize=True) == 0
    assert f(binary, normalize=True) == pytest.approx(1)
    assert f(binary, normalize=False) > 0
    assert f(binary, False) == pytest.approx(
        getattr(binary.distance, "get_treedist_" + metric)(star, False)
    )


def test_matching_shapes_and_legacy_helpers():
    """Reject unsupported MS inputs and check compatibility bindings."""
    t = toytree.tree("((a,b),(c,d));")
    star = toytree.tree("(a,b,c,d);")
    with pytest.raises(ToytreeError):
        t.distance.get_treedist_rfg_ms(star)
    with pytest.raises(ToytreeError):
        t.distance.get_treedist_rfg_ms(t, True)
    b = list(t.iter_bipartitions())
    assert t.distance.get_trees_mutual_clust_info_dist(t) == 0
    assert t.distance.get_trees_mutual_clust_info_dist_from_biparts(b, b) == 0


def reference_quartets(tree):
    """Four-point criterion on unit graph distances, independent of enum API."""
    tips = {n.name: n.idx for n in tree[: tree.ntips]}
    d = {
        i: {j: len(p) - 1 for j, (p, _) in paths(tree, i).items()}
        for i in tips.values()
    }
    result = {}
    for quartet in itertools.combinations(sorted(tips), 4):
        a, b, c, e = [tips[n] for n in quartet]
        sums = [d[a][b] + d[c][e], d[a][c] + d[b][e], d[a][e] + d[b][c]]
        result[quartet] = None if len(set(sums)) == 1 else sums.index(min(sums))
    return result


@pytest.mark.parametrize("n1", ["((a,b),(c,d),e);", "(a,b,c,d,e);", "((a,c),b,(d,e));"])
@pytest.mark.parametrize("n2", ["((a,b),(c,d),e);", "(a,b,c,d,e);", "((a,c),b,(d,e));"])
def test_quartet_counts_and_formulas(n1, n2):
    """Validate every quartet count and score independently."""
    a, b = map(toytree.tree, (n1, n2))
    x, y = reference_quartets(a), reference_quartets(b)
    counts = dict(S=0, D=0, U=0, R1=0, R2=0)
    for q in x:
        if x[q] is None and y[q] is None:
            k = "U"
        elif x[q] is None:
            k = "R2"
        elif y[q] is None:
            k = "R1"
        else:
            k = "S" if x[q] == y[q] else "D"
        counts[k] += 1
    counts.update(Q=len(x), N=len(x))
    assert get_quartet_comparison(a, b) == counts
    dist = a.distance.get_treedist_quartets(b)
    sim = a.distance.get_treedist_quartets(b, similarity=True)
    S, D, U, R1, R2, N = [counts[k] for k in ["S", "D", "U", "R1", "R2", "N"]]

    def ratio(a, b):
        return a / b if b else np.nan

    expected = [
        ratio(D, N),
        1 - ratio(S, N),
        1 - ratio(S, S + D),
        1 - ratio(S, S + D + U),
        1 - ratio(S + U, N),
        ratio(2 * D + R1 + R2, 2 * D + 2 * S + R1 + R2),
        ratio(2 * D + R1 + R2, N),
        1 - ratio(S + (R1 + R2 + U) / 3, N),
        ratio(2 * D + R1 + R2, 2 * D + S + R1 + R2),
    ]
    np.testing.assert_allclose(dist[list(QUARTET_METRICS)], expected, equal_nan=True)
    np.testing.assert_allclose(
        dist[list(QUARTET_METRICS)] + sim[list(QUARTET_METRICS)],
        np.ones(9),
        equal_nan=False,
    ) if np.isfinite(expected).all() else None
    assert a.distance.get_treedist_quartets(a.root("a"))["D"] == 0


@pytest.mark.parametrize("newick", ["a;", "(a,b);", "(a,b,c);"])
def test_small_quartets(newick):
    """Return undefined scores when no four-tip subsets exist."""
    t = toytree.tree(newick)
    s = t.distance.get_treedist_quartets(t)
    assert s[list(QUARTET_METRICS)].isna().all()
    assert s["Q"] == 0


def test_information_exact_and_large():
    """Compare log-space information with exact combinatorics."""

    def double(k):
        return math.prod(range(1, k + 1, 2))

    for n in range(4, 20):
        for a in range(2, n - 1):
            expected = math.log2(double(2 * n - 5)) - math.log2(
                double(2 * a - 3) * double(2 * (n - a) - 3)
            )
            assert u._get_phylo_info(a, n - a) == pytest.approx(expected)
        for a, b in itertools.combinations(range(2, n - 1), 2):
            prob = (
                double(2 * (b - a + 1) - 3)
                * double(2 * a - 3)
                * double(2 * (n - b) - 3)
                / double(2 * n - 5)
            )
            assert u._get_phylo_info_two_splits(n, a, b) == pytest.approx(
                -math.log2(prob)
            )
    assert np.isfinite(u._get_phylo_info(2500, 2500))
    t = toytree.rtree.unittree(200, seed=1)
    assert t.distance.get_treedist_rfi(t) == pytest.approx(0)


def test_bruteforce_split_matching():
    # Enumerate all assignments for two three-split trees.
    """Enumerate assignments to check the optimal matching independently."""
    a = toytree.tree("(((a,b),c),((d,e),f));")
    b = toytree.tree("(((a,d),b),((c,f),e));")
    sa = [s for s in split_map(a) if min(map(len, s)) > 1]
    sb = [s for s in split_map(b) if min(map(len, s)) > 1]

    def mismatch(s, t):
        x, y = map(set, s)
        v, w = map(set, t)
        return min(len(x ^ v), len(x ^ w))

    expected = min(
        sum(mismatch(sa[i], sb[j]) for i, j in enumerate(perm))
        for perm in itertools.permutations(range(len(sb)))
    )
    assert a.distance.get_treedist_rfg_ms(b) == expected
    for metric, score in [
        ("msi", u._get_two_splits_matching_split_phylo_info),
        ("spi", u._get_two_splits_shared_phylo_info),
        ("mci", u._get_two_splits_entropy_info),
    ]:
        best = max(
            sum(score(sa[i], sb[j]) for i, j in enumerate(perm))
            for perm in itertools.permutations(range(len(sb)))
        )
        info = u._get_split_entropy if metric == "mci" else u._get_split_phylo_info
        expected = sum(map(info, sa)) + sum(map(info, sb)) - 2 * best
        assert getattr(a.distance, "get_treedist_rfg_" + metric)(
            b, False
        ) == pytest.approx(expected)


def test_all_five_tip_binary_pairs():
    """Check all pairs of five-tip binary topologies for metric invariants."""
    trees = []
    labels = set("abcde")
    for singleton in sorted(labels):
        rest = sorted(labels - {singleton})
        for partner in rest[1:]:
            pair = (rest[0], partner)
            other = sorted(set(rest) - set(pair))
            trees.append(
                toytree.tree(
                    f"(({pair[0]},{pair[1]}),({other[0]},{other[1]}),{singleton});"
                )
            )
    for a, b in itertools.product(trees, repeat=2):
        sa = {s for s in split_map(a) if min(map(len, s)) > 1}
        sb = {s for s in split_map(b) if min(map(len, s)) > 1}
        assert a.distance.get_treedist_rf(b) == len(sa ^ sb)
        for metric in ["rfi", "rfg_ms", "rfg_msi", "rfg_spi", "rfg_mci"]:
            x = getattr(a.distance, "get_treedist_" + metric)(b, False)
            y = getattr(b.distance, "get_treedist_" + metric)(a, False)
            assert x >= -1e-12 and x == pytest.approx(y)
            if sa == sb:
                assert x == pytest.approx(0, abs=1e-12)
        if sa == sb:
            assert a.distance.get_treedist_quartets(b)["symmetric_divergence"] == 0

    distances = np.array(
        [[a.distance.get_treedist_rf(b) for b in trees] for a in trees]
    )
    for k in range(len(trees)):
        assert np.all(distances <= distances[:, k, None] + distances[None, k, :])


def test_four_tip_quartet_extremes():
    """Check the exact identity and maximal conflict that exposed the bug."""
    a = toytree.tree("((a:0,b:0):0,(c:0,d:0):0);")
    b = toytree.tree("((a,c),(b,d));")
    assert a.distance.get_treedist_quartets(a)["symmetric_divergence"] == 0
    assert a.distance.get_treedist_quartets(b)["symmetric_divergence"] == 2
    assert (
        a.distance.get_treedist_quartets(b, similarity=True)["symmetric_divergence"]
        == -1
    )
    assert a.distance.get_treedist_quartets(b)["D"] == 1
