"""Strict explicit drawing instructions shared by Python and figure replay."""

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError
from toytree.utils.src.layout_validation import normalize_layout, parse_circular_layout


@pytest.fixture
def tree():
    """Small rooted tree with a stem and duplicate basal support."""
    return toytree.tree("((a:1,b:1)95:1,(c:1,d:1)95:1):0.5;")


@pytest.mark.parametrize(
    "layout,expected",
    [
        (" R ", "r"),
        ("U", "u"),
        ("un", "unrooted"),
        ("unr", "unrooted"),
        ("unro", "unrooted"),
        ("unroot", "unrooted"),
        ("UNROOTED", "unrooted"),
        ("c", "c"),
        (" C350-10 ", "c350-10"),
        ("c360", "c360"),
    ],
)
def test_layout_aliases_and_geometry(tree, layout, expected):
    """Canonical aliases retain identical projected coordinates."""
    assert normalize_layout(layout) == expected
    _, _, first = tree.draw(layout=layout)
    _, _, second = tree.draw(layout=expected)
    assert first.layout == expected
    np.testing.assert_array_equal(first.ntable, second.ntable)


@pytest.mark.parametrize(
    "layout",
    [
        "",
        "invalid",
        "unknown",
        "unrooted-typo",
        "circle",
        "c0",
        "c361",
        "c0-0",
        "c-10",
        "c0-361",
        "c90.5",
        2,
        False,
        [],
        {},
    ],
)
def test_invalid_layouts_fail_before_canvas(tree, layout, monkeypatch):
    """Bad explicit layouts do not enter rendering or mutate caller data."""
    import toyplot

    before = tree.write(include_metadata=True)
    monkeypatch.setattr(
        toyplot, "Canvas", lambda *a, **k: pytest.fail("created canvas")
    )
    with pytest.raises(ToytreeError):
        tree.draw(layout=layout)
    assert tree.write(include_metadata=True) == before


@pytest.mark.parametrize(
    "layout,bounds",
    [
        ("c", (0, 360, 360, True)),
        ("c350-10", (350, 370, 20, False)),
        ("c360-0", (0, 360, 360, True)),
        ("c360000000000000000000-10", (0, 10, 10, False)),
    ],
)
def test_circular_bounds_without_iterative_wrapping(layout, bounds):
    """Large wrapped endpoints use the same bounded arithmetic as small fans."""
    assert parse_circular_layout(layout) == bounds


@pytest.mark.parametrize("option", ["node_labels", "edge_labels", "tip_labels"])
@pytest.mark.parametrize("fmt", ["{", "{1}", "{named}", "{} {}", "{0!x}"])
def test_bad_format_syntax_even_when_missing_and_hidden(tree, option, fmt):
    """Syntax errors cannot disappear behind masks or missing observations."""
    tree = tree.set_node_data("X", {i: None for i in range(tree.nnodes)})
    with pytest.raises(ToytreeError, match=option):
        tree.draw(**{option: ("X", fmt)}, node_mask=True, edge_mask=True)


@pytest.mark.parametrize("option", ["node_labels", "edge_labels", "tip_labels"])
def test_explicit_value_errors_have_context(tree, option):
    """User-requested numeric formatting of names must fail visibly."""
    with pytest.raises(ToytreeError, match=rf"{option}.*feature 'name'.*node 0"):
        tree.draw(**{option: ("name", "{:.2f}")})
    # The implicit numeric formatter still permits normal string labels.
    tree.draw(**{option: "name"})


@pytest.mark.parametrize("option", ["node_labels", "edge_labels", "tip_labels"])
def test_callable_formats_and_errors(tree, option):
    """Keep extra callable arguments and contextualize failures."""
    tree.draw(**{option: ("dist", round, 2)})

    def fail(value):
        raise ValueError("bad transform")

    with pytest.raises(ToytreeError, match=rf"{option}.*node 0.*bad transform"):
        tree.draw(**{option: ("dist", fail)})


def test_edge_missing_policy_and_container_format(tree):
    """Missing edges stay blank and supported containers can be formatted."""
    tree[0].X = None
    tree[1].X = [1, 2]
    calls = []

    def label(value):
        calls.append(value)
        return str(value[1])

    _, _, mark = tree.draw(edge_labels=("X", label), edge_mask=False)
    assert calls == [[1, 2]]
    assert mark.edge_labels[0] == "" and mark.edge_labels[1] == "2"
    tree.draw(edge_labels=("X", "{0[1]}"), edge_mask=False)


def test_annotation_consumers_reject_bad_explicit_formats(tree):
    """Shared label validators apply to annotation entrypoints too."""
    _, axes, _ = tree.draw()
    for function in [
        tree.annotate.add_node_labels,
        tree.annotate.add_edge_labels,
        tree.annotate.add_tip_text,
    ]:
        with pytest.raises(ToytreeError, match="format"):
            function(axes, labels=("dist", "{"))


def test_multitree_and_cloud_reject_invalid_instructions(tree):
    """Forwarded draw arguments retain the same shared validation."""
    trees = toytree.mtree([tree, tree.copy()])
    with pytest.raises(ToytreeError):
        trees.draw(layout="invalid")
    with pytest.raises(ToytreeError):
        trees.draw_cloud_tree(node_labels=("dist", "{"))
