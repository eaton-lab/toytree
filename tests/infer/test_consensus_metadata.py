"""Ownership, support-only mapping, and default parity through public APIs."""

import numpy as np
import pytest

import toytree
def portable_newick(tree):
    """Serialize through the public metadata writer."""
    return tree.write(features=set(tree.features) - {'idx', 'height'}, include_metadata=True) + '\n'

from toytree.infer import consensus_features, consensus_tree


@pytest.fixture
def sources():
    """Return three rooted sources with both shared and conflicting splits."""
    return toytree.mtree(
        [
            "((a:1,b:1):2,(c:1,d:1):2);",
            "((a:3,c:3):4,(b:3,d:3):4);",
            "((a:2,b:2):3,(c:2,d:2):3);",
        ]
    )


def test_defaults_match_and_support_only(sources):
    """Defaults match and support only."""
    target = sources[0]
    before = portable_newick(target)
    direct = consensus_features(target, sources)
    wrapped = sources.get_consensus_features(target)
    assert portable_newick(direct) == portable_newick(wrapped)
    assert direct.get_mrca_node("c", "d").support == 2 / 3
    assert "dist_mean" not in direct.features
    assert portable_newick(target) == before
    direct = consensus_features(target, sources, edge_features="dist")
    wrapped = sources.get_consensus_features(target, edge_features="dist")
    assert portable_newick(direct) == portable_newick(wrapped)
    assert direct.get_nodes("a")[0].dist_count == 3
    assert direct.get_nodes("a")[0].dist_mean == 2


@pytest.mark.parametrize("argument", ["conditional", "ultrametric"])
@pytest.mark.parametrize("value", ["false", 0, 1, None, [], {}])
def test_boolean_parameters_are_not_truthiness(sources, argument, value):
    """Boolean parameters are not truthiness."""
    with pytest.raises(TypeError, match="Boolean"):
        consensus_features(sources[0], sources, **{argument: value})
    with pytest.raises(TypeError, match="Boolean"):
        sources.get_consensus_features(sources[0], **{argument: value})


def test_custom_ownership_notes_and_no_orphan_raw_feature(sources):
    """Custom ownership notes and no orphan raw feature."""
    annotated = [
        t.set_node_data(
            "rate",
            default=i + 1,
            edge=True,
            metadata={"notes": {"units": "per-time", "replicate": i}},
        )
        for i, t in enumerate(sources)
    ]
    out = consensus_features(sources[0], annotated, features="rate")
    assert "rate" not in out.feature_metadata
    assert "rate" not in out.features
    assert out.get_nodes("a")[0].rate_mean == 2
    assert out.get_nodes("a")[0].rate_count == 3
    assert out.get_mrca_node("c", "d").rate_mean == 2
    assert out.get_mrca_node("c", "d").rate_count == 2
    assert out.feature_metadata["rate_mean"] == {
        "association": "edge",
        "notes": {
            "source_feature": "rate",
            "statistic": "mean",
            "source_notes": {"units": "per-time"},
        },
    }
    assert not hasattr(out[-1], "rate")
    restored = toytree.tree(portable_newick(out))
    assert restored.feature_metadata == out.feature_metadata
    assert portable_newick(restored) == portable_newick(
        toytree.tree(portable_newick(restored))
    )
    assert "rate_mean" in restored.edge_features
    assert restored[-1].rate_count == 0
    assert np.isnan(restored[-1].rate_mean)


@pytest.mark.parametrize(
    "kind,values,states",
    [
        ("categorical", 1, [1, 2]),
        ("probabilities", [0.25, 0.75], ["x", "y"]),
    ],
)
def test_scientific_interpretation_rejected(sources, kind, values, states):
    """Scientific interpretation rejected."""
    tree = sources[0].set_node_data(
        "trait", default=values, metadata={"type": kind, "state_labels": states}
    )
    before = portable_newick(tree)
    with pytest.raises(ValueError, match=kind):
        consensus_features(sources[0], [tree], features="trait")
    assert portable_newick(tree) == before


def test_inconsistent_ownership_rejected(sources):
    """Inconsistent ownership rejected."""
    node = sources[0].set_node_data("rate", default=2)
    edge = sources[1].set_node_data("rate", default=2, edge=True)
    with pytest.raises(ValueError, match="inconsistent association"):
        consensus_features(node, [node, edge], features="rate")
    with pytest.raises(ValueError, match="node association"):
        consensus_features(node, [node], edge_features="rate")


def test_generated_input_collision_and_refresh(sources):
    """Generated input collision and refresh."""
    tree = sources[0].set_node_data("x", default=3).set_node_data("x_mean", default=9)
    with pytest.raises(ValueError, match="conflict with generated"):
        consensus_features(tree, [tree], features=["x", "x_mean"])
    stale = tree.set_node_data(
        "x_mean",
        default=1,
        metadata={"association": "edge", "type": "categorical", "state_labels": [1]},
    )
    out = consensus_features(stale, [tree], features="x")
    assert out[0].x_mean == 3
    assert out.feature_metadata["x_mean"] == {
        "association": "node",
        "notes": {"source_feature": "x", "statistic": "mean"},
    }
    assert "x_mean" not in out.edge_features
    toytree.tree(portable_newick(out))
    assert stale[0].x_mean == 1
    assert stale.feature_metadata["x_mean"]["type"] == "categorical"


def test_support_frequency_distinct_from_sample_mean(sources):
    """Support frequency distinct from sample mean."""
    annotated = [t.set_node_data("support", default=70) for t in sources]
    out = consensus_features(sources[0], annotated, edge_features="support")
    ab = out.get_mrca_node("c", "d")
    assert ab.support == 2 / 3
    assert ab.support_mean == 70
    assert ab.support_count == 2
    assert out.feature_metadata["support"]["notes"]["scale"] == "0-1"


def test_target_annotations_survive_and_no_samples_are_missing(sources):
    """Target annotations survive and no samples are missing."""
    target = sources[0].set_node_data(
        "group",
        {"a": "001"},
        metadata={"type": "categorical", "state_labels": ["001", "002"]},
    )
    target[0].other = (None, -0.0, 2**65)
    source = sources[1].set_node_data("score", {"a": 2})
    out = consensus_features(target, [source], features="score")
    ab = out.get_mrca_node("c", "d")
    assert ab.support == 0
    assert ab.score_count == 0
    assert np.isnan(ab.score_mean)
    assert out[0].score_mean == 2
    restored = toytree.tree(portable_newick(out))
    assert restored.feature_metadata["group"] == target.feature_metadata["group"]
    assert restored[0].other == target[0].other
    assert np.signbit(restored[0].other[1])
    assert not hasattr(restored[1], "group")


def test_rooted_mapping_preserves_geometry_and_stem(sources):
    """Rooted mapping preserves geometry and stem."""
    target = sources[0].copy()
    target[-1]._dist = 12
    out = consensus_features(target, [sources[0], sources[2]], ultrametric=True)
    assert out.is_rooted()
    assert [n.dist for n in out] == [n.dist for n in target]
    assert out[-1].height_mean == 4
    assert out[-1].height_count == 2
    assert out[-1].dist == 12
    assert out.feature_metadata["height_mean"]["association"] == "node"
    assert "dist_mean" not in out.features


def test_inferred_dist_statistics_have_portable_metadata(sources):
    """Inferred dist statistics have portable metadata."""
    out = consensus_tree(sources)
    assert out.feature_metadata["dist_mean"]["association"] == "edge"
    restored = toytree.tree(portable_newick(out))
    assert restored.feature_metadata == out.feature_metadata
    assert restored.get_mrca_node("a", "b").dist_count == 2
    assert restored.get_mrca_node("a", "b").dist == 5


def test_removed_root_only_metadata_is_not_orphaned(sources):
    """Unrooting discards only removed-root attributes and their empty declarations."""
    target = sources[0].set_node_data(
        "rootnote", {sources[0].nnodes - 1: 3}, metadata={"notes": {"location": "root"}}
    )
    before = portable_newick(target)
    out = consensus_features(target, sources)
    assert "rootnote" not in out.features
    assert "rootnote" not in out.feature_metadata
    toytree.tree(portable_newick(out))
    assert portable_newick(target) == before
    rooted = consensus_features(target, sources, ultrametric=True)
    assert rooted[-1].rootnote == 3
    assert rooted.feature_metadata["rootnote"] == target.feature_metadata["rootnote"]


def test_invalid_metadata_vocabulary_rejected_before_mapping(sources):
    """Bypassed metadata editing cannot introduce unknown interpretation fields."""
    source = sources[0].set_node_data("rate", default=2)
    source._feature_metadata["rate"] = {"type": "numeric"}
    from toytree.utils import ToytreeError

    with pytest.raises(ToytreeError, match="type"):
        consensus_features(sources[0], [source], features="rate")


def test_inference_preserves_shared_length_notes(sources):
    """Inferred length summaries retain the common source unit declaration."""
    for tree in sources:
        tree.set_node_data(
            "dist", metadata={"notes": {"units": "substitutions/site"}}, inplace=True
        )
    result = consensus_tree(sources)
    assert result.feature_metadata["dist_mean"]["notes"]["source_notes"] == {
        "units": "substitutions/site"
    }
    restored = toytree.tree(portable_newick(result))
    assert restored.feature_metadata == result.feature_metadata
