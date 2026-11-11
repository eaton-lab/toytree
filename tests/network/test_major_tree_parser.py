"""Independent topology, edge-length, and input-contract checks for networks."""

import math

import pytest
import toyplot.svg

import toytree
from toytree.network import AdmixtureEvent, parse_network
from toytree.utils import ToytreeError

# The hybrid's two incoming paths have deliberately different lengths.
NETWORK = "((a:1,#H1:2::0.2):3,((b:4,c:5)#H1:6::0.8,d:7):8);"


def tip_distance(tree, first, second):
    """Sum paths directly, without the tree-distance implementation."""
    a, b = tree.get_nodes(first, second)
    ancestors = {}
    distance = 0.0
    while a is not None:
        ancestors[id(a)] = distance
        distance += a.dist
        a = a.up
    distance = 0.0
    while id(b) not in ancestors:
        distance += b.dist
        b = b.up
    return distance + ancestors[id(b)]


def test_plain_tree_preserves_names_lengths_and_metadata():
    tree, events = parse_network("((a:2,b:3)inner[&state=4]:5,c:7)root;")
    assert events == []
    assert tree.get_nodes("inner")[0].state == 4
    assert tip_distance(tree, "a", "c") == 14
    assert tree.treenode.name == "root"


@pytest.mark.parametrize("keep", [True, False])
def test_major_parent_distances_and_event_locations(keep):
    tree, (event,) = parse_network(NETWORK, keep)
    assert set(tree.get_tip_labels()) == {"a", "b", "c", "d"} | (
        {"H1"} if keep else set()
    )
    assert tip_distance(tree, "b", "c") == 9
    assert tip_distance(tree, "b", "d") == 17
    assert tip_distance(tree, "a", "b") == 22
    assert event.meta == {
        "label": "H1",
        "gamma": 0.2,
        "major_gamma": 0.8,
        "minor_length": 2,
    }
    assert event.dst == ("b", "c")
    assert event.dst_dist == 0
    assert event.src == (("H1",) if keep else ("a",))
    assert event.src_dist == (0 if keep else 1)


def test_reference_can_be_major_parent():
    tree, (event,) = parse_network(
        NETWORK.replace("0.2", "0.9").replace("0.8", "0.1"), False
    )
    assert tip_distance(tree, "a", "b") == 7
    assert tip_distance(tree, "b", "d") == 24
    assert event.meta["gamma"] == 0.1
    assert event.meta["major_gamma"] == 0.9
    assert event.meta["minor_length"] == 6
    assert event.src == ("d",)
    assert event.src_dist == 7


def test_old_gamma_failure_has_explicit_major_minor_meaning():
    tree, (event,) = parse_network("(C,D,((O,(E,#H7:::0.51)),(B,(A)#H7:::0.49)));")
    assert event.meta["major_gamma"] == 0.51
    assert event.meta["gamma"] == 0.49
    assert set(tree.get_mrca_node("A", "E").get_leaf_names()) == {"A", "E"}
    assert event.src == ("H7",)
    assert event.dst == ("A",)


@pytest.mark.parametrize(
    "fields,expected",
    [
        (("", ""), 0.5),
        ((":::0.2", ""), 0.2),
        (("", ":::0.8"), 0.2),
        ((":::0", ":::1"), 0.0),
        ((":::1", ":::0"), 0.0),
        ((":::0.5", ":::0.5"), 0.5),
    ],
)
def test_missing_complement_zero_and_tie(fields, expected):
    left, right = fields
    tree, (event,) = parse_network(f"((a,#H1{left}),((b,c)#H1{right},d));", False)
    assert event.meta["gamma"] == pytest.approx(expected)
    if expected == 0.5:
        assert set(tree.get_mrca_node("b", "d").get_leaf_names()) == {"b", "c", "d"}


def test_multiple_nested_hybrids_and_donor_relocation():
    # H1's reference donor is H2's definition, whose children move to its reference.
    text = "(((a,#H1:2::0.2)#H2:3::0.1,d:4):5,(b:6,#H2:7::0.9):8,(c:9)#H1:10::0.8);"
    tree, events = parse_network(text, False)
    h1, h2 = events
    assert [e.meta["label"] for e in events] == ["H1", "H2"]
    assert h1.src == ("a",)
    assert h1.src_dist == 1
    assert h2.dst == ("a",)
    assert set(tree.get_mrca_node("a", "b").get_leaf_names()) == {"a", "b"}
    assert tip_distance(tree, "a", "b") == 14


def test_two_connections_to_nested_recipient_resolve_after_all_edits():
    text = "(((a,#H1:0.3::0.2),#H3:0.2::0.1),(((c:0.2)#H1:0.2)#H3:0.6,d));"
    tree, events = parse_network(text)
    assert [e.dst for e in events] == [("c",), ("c",)]
    assert [e.dst_dist for e in events] == pytest.approx([0.2, 0.4])
    assert math.isclose(tip_distance(tree, "c", "d"), 2)


def test_scientific_notation_support_and_named_hybrid():
    tree, (event,) = parse_network("((a,#H1:2e-2:90:2E-1),(b)hybrid#H1:+3e-1:95:8e-1);")
    assert event.meta["gamma"] == 0.2
    assert tree.get_nodes("hybrid")[0].support == 95
    assert tree.get_nodes("hybrid")[0].dist == 0.3
    assert tree.get_nodes("H1")[0].support == 90


def test_quoted_labels_protect_punctuation_whitespace_and_hashes(tmp_path):
    text = "(('a; b, c':1,'O''Brien':2):3,'#H1':4);"
    path = tmp_path / "network;sample.nwk"
    path.write_text(text)
    tree, events = parse_network(path)
    assert events == []
    assert tree.get_tip_labels() == ["a; b, c", "O'Brien", "#H1"]
    assert path.read_text() == text


@pytest.mark.parametrize("as_path", [True, False])
def test_multiline_file(tmp_path, as_path):
    path = tmp_path / "network.nwk"
    path.write_text(NETWORK.replace(",", ",\n  "))
    tree, events = parse_network(path if as_path else str(path))
    assert len(events) == 1
    assert tip_distance(tree, "b", "d") == 17


@pytest.mark.parametrize(
    "text",
    [
        "((a,#H1),(b,c));",  # only one occurrence
        "((a,#H1),(b,#H1),(c)#H1);",  # three occurrences
        "((a)#H1,(b)#H1);",  # two definitions
        "(a,#H1,#H1);",  # two references
        "((a,#H1))#H1;",  # hybrid root
        "((a,#H1:1::0.2),(b)#H1:1::0.2);",  # inconsistent gamma
        "((a,#H1:::1.2),(b)#H1);",
        "((a,#H1:::-0.2),(b)#H1);",
        "((a,#H1:::nan),(b)#H1);",
        "((a,#H1:::inf),(b)#H1);",
        "((a,#H1:bad),(b)#H1);",
        "((a,#H1:-1),(b)#H1);",
        "(a:nan,b);",
        "(a:-1,b);",
        "(a:1,b):inf;",
        "((a,#H1:1:2:0.2:5),(b)#H1);",
        "((a,#X1),(b)#X1);",  # unsupported hybrid syntax
        "((a,#H1),a,(b)#H1);",  # duplicate taxon
        "((a,#H1),H1,(b)#H1);",  # marker collision
        "((a,,#H1),(b)#H1);",  # empty tip
        "((a,#H1)#H1,b);",  # directed self-cycle
        "(((a,#H2)#H1,b),((c,#H1)#H2,d));",  # cycle through two hybrids
        "((a)#H1,#H1,b);",  # same parent twice
        "(a,b);(c,d);",
        "(a,b); likelihood=-12",
        "(a,b)",
        "('a,b);",
        "(a[broken,b);",
        "(a:1,b:2));",
    ],
)
def test_invalid_networks_raise_informative_errors(text):
    with pytest.raises(ToytreeError):
        parse_network(text)


@pytest.mark.parametrize("value", [None, 2, [], b"(a,b);"])
def test_input_types(value):
    with pytest.raises(TypeError):
        parse_network(value)


@pytest.mark.parametrize("value", [0, 1, None, "yes"])
def test_keep_src_edges_requires_bool(value):
    with pytest.raises(TypeError, match="keep_src_edges"):
        parse_network(NETWORK, value)


def test_empty_and_unreadable_files(tmp_path):
    for path in [tmp_path / "absent", tmp_path]:
        with pytest.raises(ToytreeError, match="read network"):
            parse_network(path)
    empty = tmp_path / "empty"
    empty.touch()
    with pytest.raises(ToytreeError, match="empty"):
        parse_network(empty)


def test_dangling_donor_requires_marker():
    text = "((#H1:::0.1),((a,b)#H1:::0.9,c));"
    assert parse_network(text)[0].ntips == 4
    with pytest.raises(ToytreeError, match="retain descendants"):
        parse_network(text, False)


@pytest.mark.parametrize("layout", ["r", "l", "u", "d"])
@pytest.mark.parametrize("keep", [True, False])
def test_parser_events_render_without_mutation(layout, keep):
    tree, events = parse_network(NETWORK, keep)
    expected = repr(events)
    canvas, _, _ = tree.draw(admixture_edges=events, layout=layout)
    svg = toyplot.svg.render(canvas)
    assert svg.tag.endswith("svg")
    assert repr(events) == expected


def test_public_exports_and_independent_event_containers():
    assert toytree.AdmixtureEvent is AdmixtureEvent
    assert set(toytree.network.__all__) == {"AdmixtureEvent", "parse_network"}
    left, right = AdmixtureEvent(0, 1), AdmixtureEvent(0, 1)
    left.meta["gamma"] = 0.2
    left.style["stroke"] = "red"
    assert right.meta == right.style == {}


def test_equivalent_serializations_choose_same_backbone():
    # Same directed graph; the child-bearing occurrence has changed sides.
    equivalent = "((a:1,(b:4,c:5)#H1:2::0.2):3,(#H1:6::0.8,d:7):8);"
    first, events1 = parse_network(NETWORK, False)
    second, events2 = parse_network(equivalent, False)
    for a in "abcd":
        for b in "abcd":
            if a != b:
                assert tip_distance(first, a, b) == tip_distance(second, a, b)
    assert events1 == events2


def test_children_reordering_does_not_change_parent_selection():
    reordered = "((d:7,(c:5,b:4)#H1:6::0.8):8,(#H1:2::0.2,a:1):3);"
    first, (event1,) = parse_network(NETWORK)
    second, (event2,) = parse_network(reordered)
    assert event1.meta == event2.meta
    assert set(event1.dst) == set(event2.dst)
    for a, b in [("a", "b"), ("b", "c"), ("b", "d")]:
        assert tip_distance(first, a, b) == tip_distance(second, a, b)


def test_deep_unary_paths_do_not_require_recursion():
    text = "(" * 1100 + "a:1" + "):1" * 1100 + ";"
    tree, events = parse_network(text)
    assert events == []
    assert tree.ntips == 1
    assert tree.nnodes == 1101


def test_parsed_events_are_independent_between_calls():
    _, first = parse_network(NETWORK)
    _, second = parse_network(NETWORK)
    first[0].meta["gamma"] = 0.1
    first[0].style["stroke"] = "red"
    assert second[0].meta["gamma"] == 0.2
    assert second[0].style == {}


def test_marker_collision_only_matters_when_retaining_markers():
    tree, (event,) = parse_network("((a,#H1),H1,(b)#H1);", False)
    assert set(tree.get_tip_labels()) == {"a", "b", "H1"}
    assert event.meta["label"] == "H1"


def test_edge_metadata_and_comment_punctuation_are_preserved():
    tree, _ = parse_network(
        "((a[&text=comma;colon:value]:1[&rate=2],#H1:::0.2),(b)#H1:::0.8);"
    )
    a = tree.get_nodes("a")[0]
    assert a.text == "comma;colon:value"
    assert a.rate == 2
    assert "rate" in tree.edge_features


def test_hybrid_support_coexists_with_user_metadata():
    tree, (event,) = parse_network(
        "((a,#H1[&tag=donor]:2:90:0.2),(b)#H1[&tag=recipient]:3:95:0.8);"
    )
    marker = tree.get_nodes("H1")[0]
    assert marker.tag == "donor"
    assert marker.support == 90
    recipient = tree.get_nodes("b")[0].up
    assert recipient.tag == "recipient"
    assert recipient.support == 95
    assert event.meta["gamma"] == 0.2
