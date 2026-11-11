"""Ordinary exports may carry names as labels and support as edge comments."""

import math

import pytest

import toytree


@pytest.mark.parametrize("nexus", [False, True])
@pytest.mark.parametrize("stem", [0.0, 0.5])
def test_names_and_support_include_zero_stem(nexus, stem):
    """A zero root distance cannot suppress the root's explicit support comment."""
    tree = toytree.tree("((a:1,b:1)90:1,c:1)100;")
    tree = tree.set_node_data("name", {3: "Clade", 4: "Root"})
    tree.treenode._dist = stem
    output = tree.write(internal_labels="name", features=["support"], nexus=nexus)
    restored = toytree.tree(output)
    assert [n.name for n in restored] == [n.name for n in tree]
    assert restored[-2].support == 90 and restored[-1].support == 100
    assert restored[-1].dist == stem


@pytest.mark.parametrize("internal_labels", [None, "name", "support"])
@pytest.mark.parametrize("value", ["77", "nan"])
def test_explicit_support_takes_precedence_over_labels(internal_labels, value):
    """Explicit annotations, even NaN, survive auto and explicit label mapping."""
    output = f"((a,b)90:1[&support={value}],c)100:0[&support={value}];"
    restored = toytree.tree(output, internal_labels=internal_labels)
    for node in restored[restored.ntips :]:
        if value == "nan":
            assert math.isnan(node.support)
        else:
            assert node.support == 77
