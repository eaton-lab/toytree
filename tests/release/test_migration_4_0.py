"""Execute representative replacements from the 3.0.11 migration guide."""

import numpy as np
import pandas as pd
import pytest

import toytree


def test_generators_and_one_trait_simulation():
    tree = toytree.rtree.random_topology(
        6, model="yule", randomize_labels=False, seed=12
    )
    assert tree.get_tip_labels() == [f"r{i}" for i in range(6)]
    values = tree.pcm.simulate_continuous_trait(
        model="bm",
        params=0.5,
        root_state=2.0,
        seed=12,
    )
    assert isinstance(values, pd.Series)
    assert values.loc[tree.treenode.idx] == 2.0
    assert np.isfinite(values).all()


def test_consensus_replacements_retain_split_means_and_features():
    trees = toytree.mtree(["((a:1,b:1):2,c:1,d:1);", "((a:1,b:1):6,c:1,d:1);"])
    consensus = toytree.infer.consensus_tree(trees, min_freq=0.5)
    node = consensus.get_mrca_node("a", "b")
    assert node.dist == pytest.approx(4)
    mapped = toytree.infer.consensus_features(consensus, trees, edge_features="dist")
    node = mapped.get_mrca_node("a", "b")
    assert node.dist_mean == pytest.approx(4)
    assert node.dist_count == 2
    assert consensus.get_mrca_node("a", "b").dist == pytest.approx(4)


def test_pruning_root_stem_is_an_explicit_choice():
    tree = toytree.tree("((a:1,b:1):3,(c:1,d:1):4);")
    assert tree.mod.extract_subtree("a", "b").treenode.dist == 0
    assert tree.mod.extract_subtree("a", "b", include_stem=True).treenode.dist == 3


def test_drawing_with_explicit_options_and_edge_annotations():
    tree = toytree.tree("((a:1,b:1):1,c:2,d:2);")
    canvas, axes, _ = tree.draw(node_mask=tree.get_node_mask("a"), root_stem=False)
    labels = tree.annotate.add_tip_text(axes, labels="name")
    markers = tree.annotate.add_edge_markers(axes, size=8)
    assert canvas is not None and labels is not None and markers is not None


def test_ctmc_root_prior_does_not_replace_stationary_distribution():
    model = toytree.pcm.get_markov_model(nstates=2, model="ER", root_prior=[1.0, 0.0])
    assert np.allclose(model.root_prior, [1.0, 0.0])
    assert np.allclose(model.qmatrix.sum(axis=1), 0)
