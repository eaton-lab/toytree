"""Independent set-based transfer distances and workflow support plumbing."""

import json
import numpy as np
import pytest
import toytree
from toytree.infer.src.trees._split_support import map_split_support
from toytree.utils import ToytreeError


def oracle(target, replicates):
    """Enumerate both orientations of every edge without canonical split helpers."""
    names = set(target.get_tip_labels())
    values = {}
    for node in target:
        side = set(node.get_leaf_names())
        p = min(len(side), len(names - side))
        if node.is_root() or p <= 1:
            continue
        distances = []
        for tree in replicates:
            candidates = []
            for edge in tree:
                if not edge.is_root():
                    other = set(edge.get_leaf_names())
                    candidates.extend([len(side ^ other), len(side ^ (names - other))])
            distances.append(min(candidates))
        values[node.idx] = 1 - np.mean(distances) / (p - 1)
    return values


def test_hand_calculated_and_unresolved():
    target = toytree.tree("((a,b,c),(d,e,f));")
    exact = target.copy()
    near = toytree.tree("((a,b),(c,d,e,f));")
    star = toytree.tree("(a,b,c,d,e,f);")
    # A terminal or two-tip edge is one transfer away from ABC in near.
    for reps, expected in [
        ([exact], 1),
        ([near], 0.5),
        ([star], 0),
        ([exact, near, star], 0.5),
    ]:
        result = map_split_support(target, reps, "tbe")
        assert result[-2].support == expected
        assert result[-3].support == expected  # both drawing-root edges
        assert np.isnan(result[-1].support)
        assert all(np.isnan(n.support) for n in result[: result.ntips])
    assert map_split_support(target, [near], "fbp")[-2].support == 0


@pytest.mark.parametrize("seed", range(8))
def test_random_set_oracle_and_preservation(seed):
    target = toytree.rtree.unittree(12, seed=seed)
    reps = [toytree.rtree.unittree(12, seed=seed + i + 10) for i in range(5)]
    before = target.write()
    result = map_split_support(target, reps, "tbe")
    for idx, value in oracle(target, reps).items():
        assert result[idx].support == pytest.approx(value)
        assert 0 <= value <= 1
    assert target.write() == before
    assert result.get_topology_id() == target.get_topology_id()
    assert [n.dist for n in result] == [n.dist for n in target]
    rooted = target.root("r0")
    rerooted = map_split_support(rooted, [t.root("r1") for t in reps], "tbe")
    for idx, value in oracle(rooted, reps).items():
        assert rerooted[idx].support == pytest.approx(value)


def test_empty_mismatch_unary_and_validation():
    target = toytree.tree("(((a,b,c)),(d,e,f));")
    assert all(np.isnan(n.support) for n in map_split_support(target, [], "tbe"))
    result = map_split_support(target, [target], "tbe")
    for idx in oracle(target, [target]):
        assert result[idx].support == 1
    with pytest.raises(ToytreeError):
        map_split_support(target, [toytree.tree("(a,b,c);")], "tbe")
    for method in [
        toytree.infer.infer_distance_tree,
        toytree.infer.infer_likelihood_tree,
        toytree.infer.bootstrap_distance_tree,
        toytree.infer.bootstrap_likelihood_tree,
    ]:
        with pytest.raises(ToytreeError, match="support_method"):
            method(None, support_method="invalid")


@pytest.mark.parametrize("kind", ["distance", "likelihood"])
def test_workflow_and_consensus(kind, tmp_path):
    ref = toytree.tree("((a:.1,b:.1):.02,(c:.1,d:.1):.02,e:.1,f:.1);")
    data = ref.pcm.simulate_sequence_alignment(100, seed=12, return_type="alignment")
    method = getattr(toytree.infer, f"infer_{kind}_tree")
    kwargs = dict(nreplicates=3, seed=12, full=True)
    fbp = method(data, **kwargs)
    out = tmp_path / "tbe.json"
    tbe = method(data, support_method="tbe", json_file=out, **kwargs)
    assert json.loads(out.read_text())
    assert tbe["settings"]["support_method"] == "tbe"
    assert tbe["bootstrap"]["support_method"] == "tbe"
    for a, b in zip(fbp["bootstrap"]["trees"], tbe["bootstrap"]["trees"]):
        assert a.write() == b.write()
    assert (
        fbp["bootstrap"]["consensus"].get_topology_id()
        == tbe["bootstrap"]["consensus"].get_topology_id()
    )
    for tree in [tbe["tree"], tbe["bootstrap"]["consensus"]]:
        for idx, value in oracle(tree, tbe["bootstrap"]["trees"]).items():
            assert tree[idx].support == pytest.approx(value)


def test_failed_distance_draws_use_accepted_denominator():
    data = toytree.Alignment.from_string(">a\nACGT\n>b\nACGN\n>c\nANGT\n")
    with pytest.warns(UserWarning):
        result = toytree.infer.bootstrap_distance_tree(
            data,
            nreplicates=100,
            seed=2,
            on_failure="report",
            support_method="tbe",
        )
    assert result["support_denominator"] == result["n_successful"] == 94
    assert result["n_failed"] == 6
    assert result["support_conditional_on_success"]


@pytest.mark.parametrize("policy", ["exclude", "include"])
def test_incomplete_tbe_accounting(policy):
    ref = toytree.tree("((a:.1,b:.1):.02,c:.1,d:.1);")
    data = ref.pcm.simulate_sequence_alignment(100, seed=12, return_type="alignment")
    with pytest.warns(UserWarning):
        result = toytree.infer.bootstrap_likelihood_tree(
            data,
            nreplicates=2,
            seed=12,
            support_method="tbe",
            search_kwargs={"max_cycles": 0},
            on_failure="report",
            on_incomplete=policy,
        )
    assert result["support_denominator"] == (2 if policy == "include" else 0)
    if policy == "exclude":
        assert result["consensus"] is None
    else:
        for idx, value in oracle(result["consensus"], result["trees"]).items():
            assert result["consensus"][idx].support == pytest.approx(value)


@pytest.mark.parametrize("method", ["fbp,tbe"])
def test_both_features(method):
    target = toytree.tree("((a,b,c),(d,e,f));")
    reps = [toytree.tree("((a,b),(c,d,e,f));")]
    result = map_split_support(target, reps, method)
    assert result[-2].fbp == result[-2].support == 0
    assert result[-2].tbe == 0.5
    assert not hasattr(target[-2], "tbe")
    for node in [result[0], result[-1]]:
        assert np.isnan(node.fbp) and np.isnan(node.tbe)
    assert all(np.isnan(n.tbe) for n in map_split_support(target, [], method))


@pytest.mark.parametrize("kind", ["distance", "likelihood"])
def test_both_workflow_features(kind, tmp_path):
    ref = toytree.tree("((a:.1,b:.1):.02,c:.1,d:.1);")
    data = ref.pcm.simulate_sequence_alignment(100, seed=12, return_type="alignment")
    result = getattr(toytree.infer, f"infer_{kind}_tree")(
        data,
        nreplicates=2,
        seed=12,
        support_method="fbp,tbe",
        full=True,
        json_file=tmp_path / "both.json",
    )
    assert result["settings"]["support_method"] == "fbp,tbe"
    assert result["bootstrap"]["support_method"] == "fbp,tbe"
    for tree in [result["tree"], result["bootstrap"]["consensus"]]:
        for idx, value in oracle(tree, result["bootstrap"]["trees"]).items():
            assert tree[idx].tbe == pytest.approx(value)
            assert tree[idx].fbp == tree[idx].support
    text = (tmp_path / "both.json").read_text()
    assert '"fbp"' in text and '"tbe"' in text


def test_typo_is_not_an_alias():
    with pytest.raises(ToytreeError, match="support_method"):
        map_split_support(toytree.tree("(a,b,c);"), [], "fpb,tbe")


def test_combined_support_features_follow_rerooting():
    """Named branch scores stay attached to unrooted splits through root changes."""
    from toytree.infer.src.trees.consensus import _split_nodes

    target = toytree.tree("((a,b,c),(d,e,f));")
    reps = [target, toytree.tree("((a,b),(c,d,e,f));")]
    result = map_split_support(target, reps, "fbp,tbe")
    assert {"fbp", "tbe"} <= result.edge_features
    names = frozenset(result.get_tip_labels())
    expected = {
        split: (nodes[0].fbp, nodes[0].tbe)
        for split, nodes in _split_nodes(result, names).items()
        if 1 < len(split) < len(names) - 1
    }
    for tree in [result.root("a"), result.unroot(), result.root("d")]:
        for split, nodes in _split_nodes(tree, names).items():
            if split in expected:
                for node in nodes:
                    assert (node.fbp, node.tbe) == expected[split]
                    assert node.support == node.fbp
